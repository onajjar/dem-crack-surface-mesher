"""One command from a simulated crack to its leak.

    python dem_crack_mesher.py crack-leak --deap results --step 10 --direction +y
    python dem_crack_mesher.py crack-leak x.csv y.csv zmin.csv zmax.csv

The crack comes from the raw broken faces of a DEAP results folder, with all
branches, or from the four surface CSV files.  Two solvers give the compressible gas
flow in it for every inlet pressure: :mod:`crack_gap3d` resolves the gas across the
gap of a single sheet, :mod:`crack_network_flow` averages over the gap and takes any
crack.  ``--solver auto`` uses the first where it can and always says which one ran.
The output folder holds ``leak_summary.json`` and, per pressure, the pressure, mass flux and Mach number of
every face.  Pressures are absolute, in pascals; lengths in metres.

A result that is not the complete solution of the equations is labelled so in the
table, in the JSON file and among the warnings.  No Tk window or display is needed.
"""

from __future__ import annotations

import argparse
import base64
import csv
import math
import shutil
import sys
from collections.abc import Callable, Sequence
from dataclasses import dataclass, replace
from datetime import datetime
from pathlib import Path

import numpy as np

from dem_crack_mesher.flow.crack_gap3d import Gap3DResult, Gap3DSettings, solve_crack_gap3d
from dem_crack_mesher.flow.crack_network import CrackNetwork, from_surface
from dem_crack_mesher.flow.crack_network_flow import (
    INLET_CONDITIONS,
    NetworkFlowResult,
    NetworkFlowSettings,
    solve_network_flow,
)
from dem_crack_mesher.flow.crack_network_tools import RoundHole, cut_round_holes
from dem_crack_mesher.flow.lcl_flow import parse_pressure_list, strict_json_dumps
from dem_crack_mesher.mesh.geometry import load_surface_csvs
from dem_crack_mesher.surface.deap_crack_network import (
    FLOW_DIRECTIONS,
    build_deap_crack_network,
    reopen_sealed_edges,
)

SUMMARY_FILE = "leak_summary.json"
FACES_FILE = "leak_faces_{:04d}"
PREVIOUS_FOLDER = "_previous_leak_runs"
FIELD_FORMATS = ("vtu", "csv", "both", "none")
SOLVERS = ("auto", "network", "3d")
GAP3D_MACH_LIMIT = 1.02  # above it a section carries more than it can
ALL_CHOKED = 0.99  # share of the leak from which the outlet pressure has no influence left
RESULT_FORMAT = "dem-crack-surface-mesher/crack-leak"
RESULT_VERSION = 1

LogFunction = Callable[[str], None]


# --------------------------------------------------------------------------- input
@dataclass(frozen=True)
class LeakHole:
    """A round hole; ``pressure`` is ``None`` when it is closed to gas."""

    hole: RoundHole
    pressure: float | None


@dataclass(frozen=True)
class LeakCrack:
    """The crack to solve and what is worth telling about how it was read."""

    network: CrackNetwork
    source: dict[str, object]
    geometry: dict[str, object]
    reopened: list[dict[str, object]]
    notes: list[str]
    warnings: list[str]
    # x, y, zmin, zmax of a crack that is one sheet; None with the reason for all others
    sheet: tuple[np.ndarray, ...] | None = None
    no_sheet: str = ""


def parse_hole(values: Sequence[str], name: str) -> LeakHole:
    """``X Y R`` with an optional fourth value: ``closed`` (default) or a pressure in Pa."""

    message = "--hole needs X Y R in metres and, optionally, 'closed' or a pressure in Pa"
    if len(values) not in (3, 4):
        raise ValueError(f"{message}; {len(values)} values were given.")
    try:
        x, y, radius = (float(value) for value in values[:3])
        state = values[3].strip().lower() if len(values) == 4 else "closed"
        pressure = None if state == "closed" else float(state)
    except ValueError as exc:
        raise ValueError(f"{message}; got {' '.join(values)!r}.") from exc
    if pressure is not None and not (math.isfinite(pressure) and pressure > 0.0):
        raise ValueError("--hole: the pressure must be an absolute pressure > 0 Pa.")
    hole = RoundHole(name, (x, y), radius)
    hole.validate()
    return LeakHole(hole, pressure)


def _cut_holes(network: CrackNetwork, holes: Sequence[LeakHole]) -> CrackNetwork:
    return cut_round_holes(network, [item.hole for item in holes])


def _close_holes(network: CrackNetwork, holes: Sequence[LeakHole]) -> CrackNetwork:
    """A rim without a tag is a wall."""

    closed = {f"hole:{item.hole.name}" for item in holes if item.pressure is None}
    tags = {name: edges for name, edges in network.edge_tags.items() if name not in closed}
    return CrackNetwork(network.vertices, network.faces, network.gap, tags)


def _statistics(network: CrackNetwork) -> dict[str, object]:
    areas, gaps = network.face_areas(), network.face_gaps()
    opened = gaps > 0.0
    return {
        "faces": len(network.faces),
        "junction_edges": len(network.junction_edges()),
        "area_m2": float(areas.sum()),
        "open_area_m2": float(areas[opened].sum()),
        "void_volume_m3": network.void_volume(),
        "mean_open_gap_m": float(np.average(gaps[opened], weights=areas[opened]))
        if opened.any()
        else 0.0,
        "largest_gap_m": float(network.gap.max()),
    }


# --------------------------------------------------------------------------- sealed edges
def _closed_edge_lines(
    x: np.ndarray, y: np.ndarray, zmin: np.ndarray, zmax: np.ndarray
) -> tuple[list[tuple[str, int, float]], list[str]]:
    """Single outermost grid lines closed at every point, and closed borders wider than that.

    The surface fit closes grid points that the displaced crack has just left: one line.
    Two or more closed lines mean that the crack ends inside the grid.
    """

    closed = zmax == zmin
    single, wider = [], []
    if closed.all():
        return single, ["every grid point is closed; no edge line was told apart."]
    for name, label, axis, lines in (
        ("row", "y", y, closed.all(axis=1)),
        ("column", "x", x, closed.all(axis=0)),
    ):
        open_lines = np.flatnonzero(~lines)
        before, after = int(open_lines[0]), int(lines.size - 1 - open_lines[-1])
        for count, index in ((before, 0), (after, lines.size - 1)):
            if count == 1:
                single.append((name, index, float(axis[index])))
            elif count > 1:
                wider.append(
                    f"{count} {name}s at {label} = {axis[index]:.6g} m are closed: the crack "
                    "ends before the edge of the grid. They stay closed."
                )
    return single, wider


def reopen_closed_edge_lines(
    x: np.ndarray, y: np.ndarray, zmin: np.ndarray, zmax: np.ndarray
) -> tuple[np.ndarray, list[dict[str, object]], list[str]]:
    """``(zmax, reopened lines, closed borders left alone)`` for a surface read from CSV.

    Only an outermost row or column that is closed at all its points while its
    neighbour is not is reopened, with the opening of that neighbour.  Partly closed
    lines, contact inside the crack and wider closed borders keep their value.
    """

    x_axis = x if np.ndim(x) == 1 else x[0]
    y_axis = y if np.ndim(y) == 1 else y[:, 0]
    single, wider = _closed_edge_lines(x_axis, y_axis, zmin, zmax)
    if not single:
        return zmax, [], wider
    limits = []
    for name, axis in (("column", x_axis), ("row", y_axis)):
        inside = np.ones(axis.size, dtype=bool)
        inside[[index for line, index, _ in single if line == name]] = False
        limits += [float(axis[inside].min()), float(axis[inside].max())]
    whole = (x_axis.min(), x_axis.max(), y_axis.min(), y_axis.max())
    repaired = reopen_sealed_edges(x_axis, y_axis, zmin, zmax, limits, whole)
    changed = repaired != zmax
    reopened = [
        {
            "line": name,
            "index": index + 1,
            "coordinate_m": coordinate,
            "points": int((changed[index] if name == "row" else changed[:, index]).sum()),
        }
        for name, index, coordinate in single
    ]
    return repaired, reopened, wider


def _describe_line(name: str, index: int, coordinate: float, points: int) -> str:
    label = "y" if name == "row" else "x"
    return f"{name} {index} ({label} = {coordinate:.6g} m, {points} points)"


def crack_from_csv(
    paths: Sequence[Path], direction: str, holes: Sequence[LeakHole], repair: bool
) -> LeakCrack:
    x, y, zmin, zmax = load_surface_csvs(*paths)
    notes, warnings, reopened = [], [], []
    if repair:
        zmax, reopened, wider = reopen_closed_edge_lines(x, y, zmin, zmax)
        for line in reopened:
            text = _describe_line(
                line["line"], line["index"], line["coordinate_m"], line["points"]
            )
            notes.append(
                f"--repair-sealed-edges reopened {text} with the opening of the next {line['line']}."
            )
        if reopened:
            warnings.append(
                "The surface files cannot prove that the walls were apart on the reopened "
                "lines. Check them against the raw DEAP data (--deap)."
            )
        else:
            notes.append("--repair-sealed-edges found nothing to reopen.")
        warnings += [f"--repair-sealed-edges: {text}" for text in wider]
    else:
        for name, index, coordinate in _closed_edge_lines(x[0], y[:, 0], zmin, zmax)[0]:
            points = x.shape[1] if name == "row" else x.shape[0]
            warnings.append(
                f"{_describe_line(name, index + 1, coordinate, points)} is closed at every "
                "point. The surface fit closes grid lines just outside the simulated points, so "
                "this may not be contact. --repair-sealed-edges reopens it; --deap uses the raw "
                "faces instead."
            )
    network = _cut_holes(from_surface(x, y, zmin, zmax, direction), holes)
    network = _close_holes(network, holes)
    source = {
        "kind": "surface_csv",
        "files": [str(Path(path).resolve()) for path in paths],
        "grid_points_y_x": list(x.shape),
    }
    sheet = None if holes else (x, y, zmin, zmax)
    return LeakCrack(
        network, source, _statistics(network), reopened, notes, warnings, sheet,
        "the crack has a round hole, which the 3D solver cannot take" if holes else "",
    )


def crack_from_deap(
    folder: Path,
    time_step: int,
    direction: str,
    holes: Sequence[LeakHole],
    *,
    orientation: str = "XY",
    bounding_box: Sequence[float] | None = None,
    repair: bool = False,
) -> LeakCrack:
    built = build_deap_crack_network(
        folder,
        time_step,
        orientation=orientation,
        flow_direction=direction,
        bounding_box=bounding_box,
        holes=[item.hole for item in holes],
    )
    network = _close_holes(built.network, holes)
    report = dict(built.report)
    warnings = list(report.pop("warnings"))
    notes = []
    if repair:
        notes.append(
            "--repair-sealed-edges: nothing to reopen; the raw broken faces are not sealed."
        )
    source = {
        "kind": "deap",
        "folder": str(Path(folder).resolve()),
        "time_step": time_step,
        "orientation": orientation,
    }
    return LeakCrack(
        network, source, {**report, **_statistics(network)}, [], notes, warnings, None,
        "raw DEAP faces can branch and overlap; the 3D solver takes one sheet on a grid",
    )


# --------------------------------------------------------------------------- result files
def face_fields(
    network: CrackNetwork, result: NetworkFlowResult, viscosity: float
) -> dict[str, np.ndarray]:
    """One value per face; the pressure of closed faces is NaN."""

    return {
        "gap_m": network.face_gaps(),
        "pressure_Pa": result.face_pressure_pa,
        "mass_flux_kg_s_m": result.face_mass_flux,
        "mach": result.face_mach,
        "reynolds": 2.0 * np.linalg.norm(result.face_mass_flux, axis=1) / viscosity,
    }


def write_vtu(
    path: Path,
    network: CrackNetwork,
    fields: dict[str, np.ndarray],
    whole: dict[str, float | None] | None = None,
) -> None:
    """VTK XML file of the mid-surface with cell data, for ParaView.

    ``whole`` holds single values for the whole crack (field data); ``None`` becomes NaN.
    """

    corners = np.where(network.is_triangle, 3, 4)
    keep = np.arange(4)[None, :] < corners[:, None]

    def array(name: str, values: np.ndarray, kind: str, dtype: str, single: bool = False) -> str:
        values = np.ascontiguousarray(values, dtype=dtype)
        columns = f' NumberOfComponents="{values.shape[1]}"' if values.ndim == 2 else ""
        columns = ' NumberOfTuples="1"' if single else columns
        data = values.tobytes()
        text = base64.b64encode(np.array([len(data)], dtype="<u8").tobytes() + data).decode()
        return f'<DataArray type="{kind}" Name="{name}"{columns} format="binary">{text}</DataArray>'

    cells = (
        array("connectivity", network.faces[keep], "Int64", "<i8"),
        array("offsets", np.cumsum(corners), "Int64", "<i8"),
        array("types", np.where(network.is_triangle, 5, 9), "UInt8", "u1"),
    )
    data = [array(name, values, "Float64", "<f8") for name, values in fields.items()]
    globals_ = [
        array(name, np.array([math.nan if value is None else value]), "Float64", "<f8", True)
        for name, value in (whole or {}).items()
    ]
    lines = [
        '<?xml version="1.0"?>',
        '<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian" '
        'header_type="UInt64">',
        "<UnstructuredGrid>",
        *(["<FieldData>", *globals_, "</FieldData>"] if globals_ else []),
        f'<Piece NumberOfPoints="{len(network.vertices)}" NumberOfCells="{len(network.faces)}">',
        f"<Points>{array('Points', network.vertices, 'Float64', '<f8')}</Points>",
        "<Cells>",
        *cells,
        "</Cells>",
        "<CellData>",
        *data,
        "</CellData>",
        "</Piece>",
        "</UnstructuredGrid>",
        "</VTKFile>",
        "",
    ]
    Path(path).write_text("\n".join(lines), encoding="utf-8")


def write_face_csv(path: Path, network: CrackNetwork, fields: dict[str, np.ndarray]) -> None:
    """One row per face; a pressure that does not exist (closed face) is left empty."""

    corners = network.vertices[network.faces]
    count = np.where(network.is_triangle, 3, 4)[:, None]
    centres = (corners.sum(axis=1) - corners[:, 3] * network.is_triangle[:, None]) / count
    columns = {f"center_{axis}_m": centres[:, i] for i, axis in enumerate("xyz")}
    columns["area_m2"] = network.face_areas()
    for name, values in fields.items():
        if values.ndim == 1:
            columns[name] = values
        else:
            stem, unit = "mass_flux", "kg_s_m"
            columns |= {f"{stem}_{axis}_{unit}": values[:, i] for i, axis in enumerate("xyz")}
    with Path(path).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["face", *columns])
        for index, row in enumerate(np.column_stack(list(columns.values())).tolist()):
            writer.writerow([index, *("" if math.isnan(value) else repr(value) for value in row)])


def _set_earlier_results_aside(folder: Path) -> Path | None:
    earlier = [folder / SUMMARY_FILE, *folder.glob("leak_faces_*.vtu")]
    earlier += folder.glob("leak_faces_*.csv")
    earlier = [path for path in earlier if path.is_file()]
    if not earlier:
        return None
    target = folder / PREVIOUS_FOLDER / datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    target.mkdir(parents=True)
    for path in earlier:
        shutil.move(str(path), str(target / path.name))
    return target


# --------------------------------------------------------------------------- 3D solver
def _gap3d_settings(
    crack: LeakCrack, settings: NetworkFlowSettings, direction: str
) -> Gap3DSettings:
    """The same loads and gas; cp and conductivity keep gamma and the Prandtl number of air."""

    base = Gap3DSettings()
    gas = settings.gas_constant / base.gas_constant
    refinement = None
    if settings.refinement > 1:
        rows, columns = crack.sheet[2].shape
        # the solver's own choice along the flow, split further
        along = int(np.clip(12000 // ((rows - 1) * (columns - 1)), 2, 4)) * settings.refinement
        across = settings.refinement
        refinement = (across, along) if direction[1] == "y" else (along, across)
    return replace(
        base,
        inlet_pressure=settings.inlet_pressure,
        outlet_pressure=settings.outlet_pressure,
        flow_direction=direction,
        inlet=settings.inlet_condition,
        bend_losses=settings.bend_losses,
        temperature=settings.temperature,
        dynamic_viscosity=settings.dynamic_viscosity,
        gas_constant=settings.gas_constant,
        heat_capacity=base.heat_capacity * gas,
        thermal_conductivity=base.thermal_conductivity
        * gas
        * (settings.dynamic_viscosity / base.dynamic_viscosity),
        refinement=refinement,
    )


@dataclass(frozen=True)
class Choking:
    """Shares of the leak that pass a section at the speed of sound.

    ``None``: the network solver finds such a section inside the crack but not how much
    of the gas passes it.
    """

    complete: bool  # the leak no longer follows the outlet pressure
    share: float | None
    inside: float | None
    outlet: float

    @property
    def where(self) -> str:
        names = [] if self.inside == 0.0 else ["inside"]
        names += ["outlet"] if self.outlet > 0.0 else []
        return " and ".join(names)


def _network_choking(result: NetworkFlowResult) -> Choking:
    outlet = result.choked_outlet_fraction
    sonic = result.max_mach >= 0.995 * result.mach_limit
    if result.choked:
        # what does not leave at the speed of sound has passed it before
        within = 0.0 if outlet >= ALL_CHOKED else 1.0 if outlet == 0.0 else None
        return Choking(True, 1.0, within, outlet)
    if sonic and outlet == 0.0:
        return Choking(False, None, None, outlet)
    return Choking(False, outlet, 0.0, outlet)


def _on_crack_faces(
    crack: LeakCrack, result: Gap3DResult, options: Gap3DSettings, direction: str
) -> tuple[NetworkFlowResult, Choking]:
    """The 3D result in the form of the network solver: one value per face of the crack."""

    x, y, _, _ = crack.sheet
    rows, columns = x.shape[0] - 1, x.shape[1] - 1
    flux, pressure = result.face_mass_flux, result.face_pressure
    fine = pressure.shape
    active = np.isfinite(pressure)
    temperature = result.layer_temperature
    sound = np.sqrt(
        options.heat_capacity
        / (options.heat_capacity - options.gas_constant)
        * options.gas_constant
        * temperature
    )
    mass = pressure / (options.gas_constant * temperature)
    mass = mass * np.diff(result.layer_edges)[:, None, None]
    # gap-mean speed over the mass-mean speed of sound, as in the solver
    mach = np.linalg.norm(flux, axis=2) / (result.face_gap * (mass * sound).sum(axis=0))
    area = np.outer(np.diff(result.y_edges), np.diff(result.x_edges)) * active

    def split(values: np.ndarray) -> np.ndarray:
        """``(rows, columns, cells of a face)`` in the order of the CSV grid."""

        blocks = values.reshape(rows, fine[0] // rows, columns, fine[1] // columns)
        blocks = np.moveaxis(blocks, 1, 2).reshape(rows, columns, -1)
        if y[0, 0] > y[-1, 0]:
            blocks = blocks[::-1]
        if x[0, 0] > x[0, -1]:
            blocks = blocks[:, ::-1]
        return blocks

    weight = split(area)
    total = split(np.outer(np.diff(result.y_edges), np.diff(result.x_edges))).sum(axis=2)

    def mean(values: np.ndarray, over: np.ndarray) -> np.ndarray:
        summed = (split(np.nan_to_num(values)) * weight).sum(axis=2)
        return np.divide(summed, over, out=np.full(over.shape, np.nan), where=over > 0.0).ravel()

    warnings = [text[:1].upper() + text[1:] + "." for text in result.warnings]
    if not active.any():
        warnings = [
            "No open path joins inlet and outlet: the leak is zero. The 3D solver counts "
            f"gaps below {1.0e6 * options.contact_threshold:g} um as closed."
        ]
    axis, last = (0, -1) if direction[1] == "y" else (1, -1)
    last = last if direction[0] == "+" else 0
    leaving = np.nan_to_num(np.abs(np.take(flux[..., 1 - axis], last, axis=axis)))
    leaving = leaving * np.diff(result.x_edges if axis == 0 else result.y_edges)
    sonic = np.nan_to_num(result.outlet_pressure) > options.outlet_pressure * (1.0 + 1.0e-9)
    fraction = float(leaving[sonic].sum() / leaving.sum()) if leaving.any() else 0.0
    choking = Choking(
        result.choked_share >= ALL_CHOKED, result.choked_share, result.choked_inside, fraction
    )
    choked = choking.complete
    if fraction > 0.0 and not choked:
        warnings.append(
            f"The outlet is choked over part of its length ({100.0 * fraction:.0f} % of the "
            "leaving mass): the flow still rises a little when the outlet pressure falls."
        )
    opened = crack.network.face_gaps() > 0.0
    areas = crack.network.face_areas()
    share = weight.sum(axis=2).ravel() / total.ravel()
    missing = float((areas * (1.0 - share))[opened].sum() / max(areas[opened].sum(), 1.0e-300))
    if active.any() and missing > 0.01:
        warnings.append(
            f"The 3D solver leaves out {100.0 * missing:.0f} % of the open crack area: cells with "
            f"a corner gap below {1.0e6 * options.contact_threshold:g} um or without a path "
            "from inlet to outlet."
        )
    entering = result.mass_flow_kg_s
    found = NetworkFlowResult(
        mass_flow_kg_s=entering,
        mass_flow_out_kg_s=result.mass_flow_out_kg_s,
        hole_mass_flow_kg_s={},
        mass_balance_error=abs(entering - result.mass_flow_out_kg_s) / entering
        if entering > 0.0
        else 0.0,
        choked=choked,
        choked_outlet_fraction=fraction,
        outlet_sensitivity=math.nan,
        max_mach=result.max_mach,
        mach_limit=math.nan,
        max_reynolds=result.max_reynolds,
        turning_share=1.0,
        converged=result.converged,
        iterations=result.iterations,
        seconds=result.seconds,
        face_pressure_pa=mean(pressure, weight.sum(axis=2)),
        face_mass_flux=np.column_stack([mean(flux[..., k], total) for k in range(3)]),
        face_mach=split(np.nan_to_num(mach)).max(axis=2).ravel(),
        warnings=warnings,
    )
    return found, choking


# --------------------------------------------------------------------------- solve
def choose_solver(crack: LeakCrack, requested: str) -> tuple[str, str]:
    """``(solver, reason)`` for this crack; ``ValueError`` when ``3d`` cannot take it."""

    if requested not in SOLVERS:
        raise ValueError(f"solver must be one of {SOLVERS}.")
    if requested == "network":
        return "network", "--solver network was given"
    if crack.sheet is None:
        if requested == "3d":
            raise ValueError(f"--solver 3d is not possible: {crack.no_sheet}.")
        return "network", crack.no_sheet
    if requested == "3d":
        return "3d", "--solver 3d was given"
    return "3d", "the crack is a single sheet without holes"


def _solve_case(
    crack: LeakCrack, settings: NetworkFlowSettings, direction: str, solver: str, requested: str
) -> tuple[NetworkFlowResult, Choking, str, str]:
    """``(result, choking, solver that gave it, why it is not the chosen one)``."""

    def network(failure: str, warning: str = "") -> tuple[NetworkFlowResult, Choking, str, str]:
        found = solve_network_flow(crack.network, settings)
        if warning:
            found = replace(found, warnings=[warning, *found.warnings])
        return found, _network_choking(found), "network", failure

    if solver == "network":
        return network("")
    settings.check()
    options = _gap3d_settings(crack, settings, direction)
    failure = ""
    if not settings.inlet_pressure > settings.outlet_pressure:
        failure = "the 3D solver needs an inlet pressure above the outlet pressure"
        if requested == "3d":
            raise ValueError(f"--solver 3d is not possible: {failure}.")
        return network(failure)
    try:
        found = solve_crack_gap3d(*crack.sheet, options)
    except (ValueError, RuntimeError, ArithmeticError, MemoryError, np.linalg.LinAlgError) as exc:
        text = str(exc).removeprefix("crack_gap3d: ").rstrip(".") or type(exc).__name__
        failure = f"The 3D solver failed ({text})"
    else:
        result, choking = _on_crack_faces(crack, found, options, direction)
        if not found.converged:
            failure = f"The 3D solver did not converge ({'; '.join(found.warnings)})"
        elif found.max_mach > GAP3D_MACH_LIMIT:
            failure = (
                f"The 3D solver gives Mach {found.max_mach:.2f}, more than a narrow section can "
                "pass"
            )
        elif result.mass_flow_out_kg_s > 0.0 or requested == "3d":
            return result, choking, "3d", ""
        else:
            failure = (
                "The 3D solver finds no open path; it counts gaps below "
                f"{1.0e6 * options.contact_threshold:g} um as closed"
            )
    other = network(failure, f"{failure}. This result comes from the network solver instead.")
    if failure.startswith("The 3D solver finds") and other[0].mass_flow_out_kg_s == 0.0:
        return result, choking, "3d", ""
    return other


def solution_state(result: NetworkFlowResult) -> str:
    """``complete``, ``incomplete``, ``not converged`` or ``no open path``."""

    if not result.converged:
        return "not converged"
    if result.turning_share < 1.0:
        return "incomplete"
    if any(text.startswith("No open path") for text in result.warnings):
        return "no open path"
    return "complete"


def _case_summary(
    pressure: float, result: NetworkFlowResult, choking: Choking, solver: str
) -> dict[str, object]:
    return {
        "inlet_pressure_Pa": pressure,
        "solver": solver,
        "mass_flow_out_kg_s": result.mass_flow_out_kg_s,
        "mass_flow_in_kg_s": result.mass_flow_kg_s,
        "hole_mass_flow_kg_s": result.hole_mass_flow_kg_s,
        "max_mach": result.max_mach,
        "mach_limit": None if math.isnan(result.mach_limit) else result.mach_limit,
        "max_reynolds": result.max_reynolds,
        "choked": choking.complete,
        "choked_where": choking.where,
        "choked_share": choking.share,
        "choked_inside_share": choking.inside,
        "choked_outlet_fraction": choking.outlet,
        "solution": solution_state(result),
        "turning_share": result.turning_share,
        "converged": result.converged,
        "mass_balance_error": result.mass_balance_error,
        "iterations": result.iterations,
        "seconds": result.seconds,
        "warnings": list(result.warnings),
    }


def run_leak(
    crack: LeakCrack,
    pressures: Sequence[float],
    settings: NetworkFlowSettings,
    folder: Path,
    *,
    direction: str,
    holes: Sequence[LeakHole] = (),
    repair: bool = False,
    fields: str = "vtu",
    solver: str = "auto",
    log: LogFunction | None = None,
) -> dict[str, object]:
    """Solve every inlet pressure, write the output folder and return the summary."""

    if fields not in FIELD_FORMATS:
        raise ValueError(f"fields must be one of {FIELD_FORMATS}.")
    chosen, reason = choose_solver(crack, solver)
    say = log or (lambda _message: None)
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    aside = _set_earlier_results_aside(folder)
    if aside is not None:
        say(f"Earlier results moved to {aside}")
    cases = []
    for number, pressure in enumerate(pressures, start=1):
        case_settings = NetworkFlowSettings(
            **{**vars(settings), "inlet_pressure": float(pressure)}
        )
        result, choking, used, instead = _solve_case(
            crack, case_settings, direction, chosen, solver
        )
        case = _case_summary(float(pressure), result, choking, used)
        case["solver_reason"] = instead or reason
        values = face_fields(crack.network, result, settings.dynamic_viscosity)
        name = FACES_FILE.format(number)
        if fields in ("vtu", "both"):
            whole = {
                "choked_share": choking.share,
                "choked_inside_share": choking.inside,
                "choked_outlet_share": choking.outlet,
            }
            write_vtu(folder / f"{name}.vtu", crack.network, values, whole)
        if fields in ("csv", "both"):
            write_face_csv(folder / f"{name}.csv", crack.network, values)
        if fields != "none":
            case["faces_file"] = f"{name}.{'csv' if fields == 'csv' else 'vtu'}"
        cases.append(case)
        say(
            f"Solved {number} of {len(pressures)}: {pressure:g} Pa in {result.seconds:.1f} s, "
            f"{used} solver"
        )
    summary = {
        "format": RESULT_FORMAT,
        "version": RESULT_VERSION,
        "input": crack.source,
        "flow_direction": direction,
        "outlet_pressure_Pa": settings.outlet_pressure,
        "temperature_K": settings.temperature,
        "dynamic_viscosity_Pa_s": settings.dynamic_viscosity,
        "gas_constant_J_kg_K": settings.gas_constant,
        "solver": {
            "requested": solver,
            "chosen": chosen,
            "reason": reason,
            "used": list(dict.fromkeys(case["solver"] for case in cases)),
        },
        "inlet_condition": settings.inlet_condition,
        "entrance_loss": settings.entrance_loss,
        "exit_loss": settings.exit_loss,
        "bend_losses": settings.bend_losses,
        "refinement": settings.refinement,
        "holes": [
            {
                "name": item.hole.name,
                "x_m": item.hole.center[0],
                "y_m": item.hole.center[1],
                "radius_m": item.hole.radius,
                "state": "closed" if item.pressure is None else "at pressure",
                "pressure_Pa": item.pressure,
            }
            for item in holes
        ],
        "repair_sealed_edges": {"requested": repair, "reopened": crack.reopened},
        "geometry": crack.geometry,
        "notes": crack.notes,
        "warnings": crack.warnings,
        "all_complete": all(case["solution"] == "complete" for case in cases),
        "cases": cases,
    }
    text = strict_json_dumps(summary, indent=2) + "\n"
    (folder / SUMMARY_FILE).write_text(text, encoding="utf-8")
    return summary


def format_summary(summary: dict[str, object]) -> str:
    """The text shown on screen: notes, warnings, then one line per pressure."""

    outlet = summary["outlet_pressure_Pa"]
    geometry = summary["geometry"]
    lines = [
        f"Crack leak, air from inlet to outlet along {summary['flow_direction']}, "
        f"outlet at {outlet:g} Pa, {summary['temperature_K']:g} K",
        f"Crack: {geometry['faces']} faces, open area {geometry['open_area_m2']:.4g} m2, "
        f"mean open gap {1.0e6 * geometry['mean_open_gap_m']:.4g} um, "
        f"void volume {1.0e6 * geometry['void_volume_m3']:.4g} cm3",
        f"Solver: {summary['solver']['chosen']}, because {summary['solver']['reason']}",
        f"Inlet: {summary['inlet_condition']}, "
        + (
            "the inlet pressure acts in the inlet section"
            if summary["inlet_condition"] == "static"
            else "the inlet pressure is that of still gas in front of the crack"
        ),
    ]
    if not summary["bend_losses"]:
        lines.append("Folds: without the pressure loss at folds (--no-bend-losses)")
    for case in summary["cases"]:
        if case["solver"] != summary["solver"]["chosen"]:
            lines.append(
                f"At {case['inlet_pressure_Pa']:g} Pa the {case['solver']} solver was used: "
                f"{case['solver_reason']}"
            )
    for hole in summary["holes"]:
        state = "closed" if hole["pressure_Pa"] is None else f"at {hole['pressure_Pa']:g} Pa"
        lines.append(
            f"Hole {hole['name']}: x = {hole['x_m']:g} m, y = {hole['y_m']:g} m, "
            f"radius {hole['radius_m']:g} m, {state}"
        )
    lines += [f"NOTE: {note}" for note in summary["notes"]]
    found = [f"WARNING: {text}" for text in summary["warnings"]]
    for case in summary["cases"]:
        found += [
            f"WARNING at {case['inlet_pressure_Pa']:g} Pa: {text}" for text in case["warnings"]
        ]
    if found:
        rule = "=" * 78
        lines += ["", rule, *found, rule]
    lines += [
        "",
        f"{'Inlet (Pa)':>12} {'over (bar)':>11} {'leak (kg/s)':>12} {'max Mach':>9} "
        f"{'max Re':>8} {'choked':>14} {'solver':>8}  solution",
    ]
    for case in summary["cases"]:
        head = (
            f"{case['inlet_pressure_Pa']:>12g} "
            f"{(case['inlet_pressure_Pa'] - outlet) / 1.0e5:>11.4g} "
        )
        state = case["solution"]
        if state == "not converged":
            lines.append(
                f"{head}{'-':>12} {'-':>9} {'-':>8} {'-':>14} "
                f"{case['solver']:>8}  NOT CONVERGED, no result"
            )
            continue
        choked = "yes" if case["choked"] else "partly" if case["choked_where"] else "no"
        if case["choked_where"]:
            choked += f", {case['choked_where'].replace('inside and outlet', 'both')}"
        if state == "incomplete":
            share = math.floor(100.0 * case["turning_share"])
            state = f"INCOMPLETE: {share} % of the turning term, see the warning"
        lines.append(
            f"{head}{case['mass_flow_out_kg_s']:>12.4e} {case['max_mach']:>9.3f} "
            f"{case['max_reynolds']:>8.0f} {choked:>14} {case['solver']:>8}  {state}"
        )
        if case["hole_mass_flow_kg_s"]:
            flows = [f"inlet {case['mass_flow_in_kg_s']:.4e} kg/s"]
            flows += [
                f"hole {name} {flow:.4e} kg/s"
                for name, flow in case["hole_mass_flow_kg_s"].items()
            ]
            lines.append(f"{'':>12} into the crack: {', '.join(flows)}")
    return "\n".join(lines)


# --------------------------------------------------------------------------- command line
def build_parser() -> argparse.ArgumentParser:
    defaults = NetworkFlowSettings()
    parser = argparse.ArgumentParser(
        description="Air leak through a crack: mass flow, Mach and Reynolds number, choking.",
        epilog="Lengths are in metres, pressures absolute in pascals.",
    )
    parser.add_argument(
        "surface",
        nargs="*",
        type=Path,
        metavar="CSV",
        help="the four surface files x.csv y.csv zmin.csv zmax.csv (instead of --deap)",
    )
    parser.add_argument(
        "--deap", type=Path, metavar="DIR", help="DEAP results folder (deap_post.h5)"
    )
    parser.add_argument("--step", type=int, metavar="N", help="time step of the DEAP results")
    parser.add_argument(
        "--orientation",
        choices=("XY", "YZ", "ZX"),
        default="XY",
        help="crack plane of the DEAP case; its axes become x, y (default XY)",
    )
    parser.add_argument(
        "--bounding-box",
        type=float,
        nargs=6,
        metavar=("XMIN", "XMAX", "YMIN", "YMAX", "ZMIN", "ZMAX"),
        help="specimen limits when the DEAP folder has no input.boundary",
    )
    parser.add_argument(
        "--direction",
        type=str.strip,
        choices=FLOW_DIRECTIONS,
        default="+y",
        help="from inlet to outlet; z only with --deap (default +y)",
    )
    parser.add_argument(
        "--inlet-pressure",
        default=str(defaults.inlet_pressure),
        metavar="P",
        help="one value, a list p1,p2,... or start:stop:step (default %(default)s)",
    )
    parser.add_argument(
        "--outlet-pressure", type=float, default=defaults.outlet_pressure, metavar="P"
    )
    parser.add_argument("--temperature", type=float, default=defaults.temperature, metavar="K")
    parser.add_argument(
        "--viscosity", type=float, default=defaults.dynamic_viscosity, metavar="PA_S"
    )
    parser.add_argument(
        "--inlet",
        "--inlet-condition",
        dest="inlet_condition",
        choices=INLET_CONDITIONS,
        default=defaults.inlet_condition,
        help="the inlet pressure acts in the inlet section (static, default) or in still gas "
        "in front of it (reservoir)",
    )
    parser.add_argument(
        "--no-bend-losses",
        dest="bend_losses",
        action="store_false",
        help="leave out the pressure loss at folds of the crack, in both solvers",
    )
    parser.add_argument(
        "--solver",
        choices=SOLVERS,
        default="auto",
        help="3d: resolved across the gap, single sheets only; network: averaged over the gap, "
        "any crack; auto (default): 3d where it is possible. The output names the solver used",
    )
    parser.add_argument(
        "--hole",
        action="append",
        nargs="+",
        default=[],
        metavar="VALUE",
        help="X Y R [closed|PRESSURE]: round hole through the crack, closed to gas (default) or "
        "at a pressure; may be repeated",
    )
    parser.add_argument(
        "--repair-sealed-edges",
        action="store_true",
        help="reopen an outermost row or column that the surface fit closed (CSV input; "
        "off by default, every reopened line is listed)",
    )
    parser.add_argument(
        "--refinement", type=int, default=1, metavar="N", help="split every face into N x N"
    )
    parser.add_argument("--fields", choices=FIELD_FORMATS, default="vtu", help="per-face files")
    parser.add_argument(
        "--output", type=Path, default=Path("crack_leak_results"), metavar="DIR",
        help="output folder (default %(default)s)",
    )
    return parser


def _allow_leading_minus(arguments: Sequence[str]) -> list[str]:
    """``-y`` and ``-2e-2`` are values here; argparse takes them for options."""

    def value(text: str) -> bool:
        if text in FLOW_DIRECTIONS:
            return True
        try:
            float(text)
        except ValueError:
            return False
        return True

    return [f" {text}" if text.startswith("-") and value(text) else text for text in arguments]


def _read_crack(args: argparse.Namespace, holes: Sequence[LeakHole]) -> LeakCrack:
    if args.deap is not None:
        if args.surface:
            raise ValueError("give either --deap or the four CSV files, not both.")
        if args.step is None:
            raise ValueError("--deap also needs --step N, the time step to use.")
        return crack_from_deap(
            args.deap,
            args.step,
            args.direction,
            holes,
            orientation=args.orientation,
            bounding_box=args.bounding_box,
            repair=args.repair_sealed_edges,
        )
    if not args.surface:
        raise ValueError("no crack given: use --deap DIR --step N or the four CSV files.")
    if len(args.surface) != 4:
        raise ValueError(
            f"the surface needs four CSV files (x, y, zmin, zmax); {len(args.surface)} given."
        )
    if args.step is not None or args.bounding_box is not None or args.orientation != "XY":
        raise ValueError("--step, --orientation and --bounding-box belong to --deap.")
    if args.direction.endswith("z"):
        raise ValueError("the direction must be +x, -x, +y or -y for CSV surfaces.")
    return crack_from_csv(args.surface, args.direction, holes, args.repair_sealed_edges)


def main(argv: list[str] | None = None) -> int:
    """0: all pressures solved; 1: at least one did not converge; 2: wrong input."""

    arguments = _allow_leading_minus(sys.argv[1:] if argv is None else argv)
    args = build_parser().parse_intermixed_args(arguments)
    try:
        try:
            pressures = parse_pressure_list(args.inlet_pressure)
        except ValueError as exc:
            raise ValueError(str(exc).removeprefix("LCL: ")) from exc
        holes = [parse_hole(values, str(i)) for i, values in enumerate(args.hole, start=1)]
        settings = NetworkFlowSettings(
            inlet_pressure=pressures[0],
            outlet_pressure=args.outlet_pressure,
            hole_pressures={
                item.hole.name: item.pressure for item in holes if item.pressure is not None
            },
            temperature=args.temperature,
            dynamic_viscosity=args.viscosity,
            inlet_condition=args.inlet_condition,
            bend_losses=args.bend_losses,
            refinement=args.refinement,
        )
        settings.check()
        crack = _read_crack(args, holes)
        summary = run_leak(
            crack,
            pressures,
            settings,
            args.output,
            direction=args.direction,
            holes=holes,
            repair=args.repair_sealed_edges,
            fields=args.fields,
            solver=args.solver,
            log=lambda message: print(message, flush=True),
        )
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    print(f"\n{format_summary(summary)}\n\nResults in {args.output.resolve()}")
    return 0 if all(case["converged"] for case in summary["cases"]) else 1


if __name__ == "__main__":
    raise SystemExit(main())
