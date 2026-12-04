"""Figures of a local cubic law result: field maps, 3D views, profiles, flow curve.

Every function draws into a ``matplotlib.figure.Figure`` it is given, so the
same code serves the embedded Tk window (``lcl_gui``) and the PNG files written
by the headless runner.  Nothing here needs a display.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from dem_crack_mesher.flow.lcl_flow import EtaTable, LCLResult, LCLSettings, evaluate_eta

INK = "#191919"
MUTED = "#666666"
GRID = "#e7e7e7"
AXIS = "#c2c2c2"
CLOSED = "#d9dde3"
SERIES = ("#257de0", "#f47230", "#00b894")
COLORMAPS = ("viridis", "cividis", "magma", "inferno", "plasma", "Blues", "turbo", "jet")
VIEWS = ("map", "surface")


@dataclass(frozen=True)
class FieldSpec:
    """How one field is labelled and drawn."""

    label: str
    unit: str
    scale: float = 1.0
    per_load: bool = True
    cmap: str = "viridis"
    signed: bool = False
    symbol: str = ""


FIELDS: dict[str, FieldSpec] = {
    "pressure": FieldSpec("Pressure", "Pa", cmap="viridis", symbol="P"),
    "temperature": FieldSpec("Temperature", "K", cmap="inferno", symbol="T"),
    "speed": FieldSpec("Velocity magnitude", "m/s", cmap="viridis", symbol="|v|"),
    "velocity_x": FieldSpec("Velocity along x", "m/s", signed=True, symbol="v_x"),
    "velocity_y": FieldSpec("Velocity along y", "m/s", signed=True, symbol="v_y"),
    "velocity_z": FieldSpec("Velocity along z", "m/s", signed=True, symbol="v_z"),
    "mass_flux": FieldSpec("Mass flux per unit width", "kg/(m s)", cmap="cividis", symbol="q"),
    "density": FieldSpec("Density", "kg/m3", cmap="cividis", symbol="rho"),
    "reynolds": FieldSpec("Local Reynolds number 2q/mu", "-", cmap="magma", symbol="Re"),
    "mach": FieldSpec("Local Mach number", "-", cmap="magma", symbol="Ma"),
    "e_n": FieldSpec("Wall-normal gap e_n", "um", 1.0e6, False, "cividis", symbol="e_n"),
    "e_z": FieldSpec("Vertical opening e_z", "um", 1.0e6, False, "cividis", symbol="e_z"),
    "eta_x": FieldSpec("Modification factor eta_x", "-", 1.0, False, "viridis", symbol="eta_x"),
    "eta_y": FieldSpec("Modification factor eta_y", "-", 1.0, False, "viridis", symbol="eta_y"),
    "K11": FieldSpec("Transmissivity K11", "m3", 1.0, False, "viridis", symbol="K11"),
    "K12": FieldSpec("Transmissivity K12", "m3", 1.0, False, signed=True, symbol="K12"),
    "K22": FieldSpec("Transmissivity K22", "m3", 1.0, False, "viridis", symbol="K22"),
    "k11": FieldSpec("Permeability k11 = K11/e", "m2", 1.0, False, "viridis", symbol="k11"),
    "k12": FieldSpec("Permeability k12 = K12/e", "m2", 1.0, False, signed=True, symbol="k12"),
    "k22": FieldSpec("Permeability k22 = K22/e", "m2", 1.0, False, "viridis", symbol="k22"),
    "slope": FieldSpec("Mid-surface slope |grad z_m|", "-", 1.0, False, "magma", symbol="slope"),
    "z_mid": FieldSpec("Mid-surface height", "mm", 1.0e3, False, "cividis", symbol="z_m"),
}


def available_fields(result: LCLResult) -> list[str]:
    """Field keys this result can show, in menu order."""

    case = result.cases[0]
    present = set(case.node_fields) | set(case.cell_fields)
    return [key for key, spec in FIELDS.items() if not spec.per_load or key in present]


def field_values(result: LCLResult, key: str, case_index: int = 0) -> tuple[np.ndarray, str]:
    """``(values, "node" | "cell")`` of one field, NaN where the crack is closed."""

    if key not in FIELDS:
        raise KeyError(f"Unknown LCL field {key!r}.")
    geometry, permeability = result.geometry, result.permeability
    closed = ~geometry.open_cells
    case = result.cases[case_index]
    if key in case.node_fields:
        return case.node_fields[key], "node"
    if key in case.cell_fields:
        return case.cell_fields[key], "cell"
    if key == "z_mid":
        return geometry.z_mid, "node"
    if key == "slope":
        return np.hypot(geometry.slope_x, geometry.slope_y), "cell"
    if key in ("e_n", "e_z"):
        return getattr(geometry, key), "cell"
    if key in ("k11", "k12", "k22"):
        index = ("k11", "k12", "k22").index(key)
        return np.where(closed, np.nan, permeability.permeability()[index]), "cell"
    values = {
        "eta_x": permeability.eta_x,
        "eta_y": permeability.eta_y,
        "K11": permeability.k11,
        "K12": permeability.k12,
        "K22": permeability.k22,
    }[key]
    return np.where(closed, np.nan, values), "cell"


def probe(
    result: LCLResult, key: str, case_index: int, x: float, y: float
) -> tuple[float, str] | None:
    """``(value in display units, unit)`` of a field at a point of the crack plane (metres).

    ``None`` outside the grid or where the crack is closed.
    """

    geometry = result.geometry
    if not (geometry.x[0] <= x <= geometry.x[-1] and geometry.y[0] <= y <= geometry.y[-1]):
        return None
    column = int(np.clip(np.searchsorted(geometry.x, x, side="right") - 1, 0, geometry.shape[1] - 1))
    row = int(np.clip(np.searchsorted(geometry.y, y, side="right") - 1, 0, geometry.shape[0] - 1))
    if not geometry.open_cells[row, column]:
        return None
    spec = FIELDS[key]
    values, location = field_values(result, key, case_index)
    if location == "cell":
        value = float(values[row, column])
    else:  # bilinear interpolation of the nodal field inside the cell
        tx = (x - geometry.x[column]) / (geometry.x[column + 1] - geometry.x[column])
        ty = (y - geometry.y[row]) / (geometry.y[row + 1] - geometry.y[row])
        value = float(
            (1 - tx) * (1 - ty) * values[row, column]
            + tx * (1 - ty) * values[row, column + 1]
            + tx * ty * values[row + 1, column + 1]
            + (1 - tx) * ty * values[row + 1, column]
        )
    if not np.isfinite(value):
        return None
    return value * spec.scale, spec.unit


def length_unit(result: LCLResult) -> tuple[float, str]:
    """``(scale, unit)`` of the plot axes: metres for large cracks, millimetres otherwise."""

    geometry = result.geometry
    extent = max(geometry.x[-1] - geometry.x[0], geometry.y[-1] - geometry.y[0])
    return (1.0, "m") if extent >= 1.0 else (1.0e3, "mm")


def _style(axis) -> None:
    axis.tick_params(colors=MUTED, labelsize=8)
    axis.xaxis.label.set_color(MUTED)
    axis.yaxis.label.set_color(MUTED)
    for spine in axis.spines.values():
        spine.set_color(AXIS)


def _load_label(result: LCLResult, case_index: int) -> str:
    case = result.cases[case_index]
    return f"P_in = {case.inlet_pressure:.6g} Pa, P_out = {case.outlet_pressure:.6g} Pa"


def _color_limits(values: np.ndarray, signed: bool) -> tuple[float, float]:
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        return 0.0, 1.0
    low, high = float(finite.min()), float(finite.max())
    if signed:
        bound = max(abs(low), abs(high)) or 1.0
        return -bound, bound
    if high <= low:
        pad = abs(high) * 1.0e-3 or 1.0e-12
        return low - pad, high + pad
    return low, high


def _cell_values(values: np.ndarray, location: str) -> np.ndarray:
    if location == "cell":
        return values
    return 0.25 * (values[:-1, :-1] + values[:-1, 1:] + values[1:, 1:] + values[1:, :-1])


def _flow_arrow(axis, result: LCLResult) -> None:
    """A small arrow outside the map giving the flow direction."""

    settings = result.settings
    delta = 0.09 * settings.flow_sign
    if settings.flow_axis == 0:
        start, end = (0.5 - delta / 2, 1.035), (0.5 + delta / 2, 1.035)
    else:
        start, end = (1.035, 0.5 - delta / 2), (1.035, 0.5 + delta / 2)
    axis.annotate(
        "",
        xy=end,
        xytext=start,
        xycoords="axes fraction",
        arrowprops={"arrowstyle": "-|>", "color": MUTED, "lw": 1.2},
        annotation_clip=False,
    )
    axis.annotate(
        "flow",
        xy=start,
        xycoords="axes fraction",
        ha="right" if settings.flow_axis == 0 else "center",
        va="center" if settings.flow_axis == 0 else "top",
        fontsize=7,
        color=MUTED,
        annotation_clip=False,
    )


def _streamlines(axis, result: LCLResult, case_index: int, scale: float) -> None:
    """Mass-flux streamlines; the flux is resampled when the grid is not uniform."""

    geometry = result.geometry
    case = result.cases[case_index]
    flux_x = np.nan_to_num(case.cell_fields["mass_flux_x"])
    flux_y = np.nan_to_num(case.cell_fields["mass_flux_y"])
    x, y = geometry.x_cells, geometry.y_cells
    if x.size < 2 or y.size < 2 or not (np.any(flux_x) or np.any(flux_y)):
        return
    uniform = np.allclose(np.diff(x), np.diff(x).mean(), rtol=1.0e-6) and np.allclose(
        np.diff(y), np.diff(y).mean(), rtol=1.0e-6
    )
    if not uniform:
        from scipy.interpolate import RegularGridInterpolator

        fine_x = np.linspace(x[0], x[-1], x.size)
        fine_y = np.linspace(y[0], y[-1], y.size)
        mesh_y, mesh_x = np.meshgrid(fine_y, fine_x, indexing="ij")
        flux_x = RegularGridInterpolator((y, x), flux_x)((mesh_y, mesh_x))
        flux_y = RegularGridInterpolator((y, x), flux_y)((mesh_y, mesh_x))
        x, y = fine_x, fine_y
    # linspace axes: streamplot rejects spacings that differ in the last bits
    axis.streamplot(
        np.linspace(x[0], x[-1], x.size) * scale,
        np.linspace(y[0], y[-1], y.size) * scale,
        flux_x,
        flux_y,
        color="#ffffff",
        linewidth=0.7,
        density=1.1,
        arrowsize=0.7,
    )


def _is_uniform(values: np.ndarray) -> bool:
    """True when the plotted values do not vary (e.g. the isothermal temperature)."""

    if values.size == 0:
        return False
    low, high = float(values.min()), float(values.max())
    return high - low <= 1.0e-9 * max(abs(high), abs(low), 1.0e-300)


def draw_field(
    figure,
    result: LCLResult,
    key: str,
    case_index: int = 0,
    *,
    view: str = "map",
    streamlines: bool = True,
    cmap: str | None = None,
    log_scale: bool = False,
) -> None:
    """Draw one field on the crack plane (``map``) or on the 3D mid-surface (``surface``)."""

    from matplotlib import colors as mcolors

    if view not in VIEWS:
        raise ValueError(f"view must be one of {VIEWS}.")
    figure.clear()
    spec = FIELDS[key]
    raw, location = field_values(result, key, case_index)
    values = np.asarray(raw, dtype=float) * spec.scale
    geometry = result.geometry
    scale, unit = length_unit(result)
    cells = np.ma.masked_invalid(_cell_values(values, location))
    cells = np.ma.masked_where(~geometry.open_cells, cells)
    low, high = _color_limits(cells.compressed(), spec.signed)
    name = cmap or spec.cmap
    if spec.signed:
        name = "RdBu_r"
        norm = mcolors.TwoSlopeNorm(vmin=low, vcenter=0.0, vmax=high)
    elif log_scale and low > 0.0 and high > low:
        norm = mcolors.LogNorm(vmin=low, vmax=high)
    else:
        norm = mcolors.Normalize(vmin=low, vmax=high)
    import matplotlib

    colormap = matplotlib.colormaps[name].copy()
    colormap.set_bad(CLOSED)
    title = f"{spec.label}" + (f"  ({_load_label(result, case_index)})" if spec.per_load else "")

    if view == "map":
        axis = figure.add_subplot(111)
        axis.set_facecolor(CLOSED)
        smooth = (
            location == "node"
            and bool(np.isfinite(values).all())
            and bool(geometry.open_cells.all())  # the smooth shading cannot show closed cells
            and not log_scale
        )
        if smooth:
            mesh = axis.pcolormesh(
                geometry.x * scale,
                geometry.y * scale,
                values,
                cmap=colormap,
                norm=norm,
                shading="gouraud",
                rasterized=True,
            )
        else:
            mesh = axis.pcolormesh(
                geometry.x * scale,
                geometry.y * scale,
                cells,
                cmap=colormap,
                norm=norm,
                shading="flat",
                rasterized=True,
            )
        if streamlines and spec.per_load:
            _streamlines(axis, result, case_index, scale)
        axis.set_xlim(geometry.x[0] * scale, geometry.x[-1] * scale)
        axis.set_ylim(geometry.y[0] * scale, geometry.y[-1] * scale)
        axis.set_aspect("equal")
        axis.set_xlabel(f"x ({unit})")
        axis.set_ylabel(f"y ({unit})")
        _style(axis)
        _flow_arrow(axis, result)
        bar = figure.colorbar(mesh, ax=axis, pad=0.07, fraction=0.046, shrink=0.82)
    else:
        axis = figure.add_subplot(111, projection="3d")
        ny, nx = cells.shape
        # at most about 160 facets per direction keeps the 3D view responsive;
        # the last node of each direction is always kept, so the whole crack is drawn
        step_y = max(1, int(np.ceil(ny / 160)))
        step_x = max(1, int(np.ceil(nx / 160)))
        rows = np.append(np.arange(0, ny, step_y), ny)
        columns = np.append(np.arange(0, nx, step_x), nx)
        mesh_x, mesh_y = np.meshgrid(geometry.x * scale, geometry.y * scale)
        height = geometry.z_mid * scale
        face = np.ma.masked_invalid(cells[np.ix_(rows[:-1], columns[:-1])])
        rgba = colormap(norm(face.filled(low)))
        rgba[np.ma.getmaskarray(face)] = mcolors.to_rgba(CLOSED)
        axis.plot_surface(
            mesh_x[np.ix_(rows, columns)],
            mesh_y[np.ix_(rows, columns)],
            height[np.ix_(rows, columns)],
            facecolors=rgba,
            rstride=1,
            cstride=1,
            shade=False,
            linewidth=0.0,
            antialiased=False,
        )
        span_x = float(geometry.x[-1] - geometry.x[0]) * scale
        span_y = float(geometry.y[-1] - geometry.y[0]) * scale
        relief = float(np.ptp(height))
        exaggeration = 1.0
        target = 0.12 * min(span_x, span_y)
        if 0.0 < relief < target:
            exaggeration = target / relief
        axis.set_box_aspect((span_x, span_y, max(relief * exaggeration, 1.0e-9 * span_x)))
        axis.set_xlabel(f"x ({unit})", fontsize=8, color=MUTED)
        axis.set_ylabel(f"y ({unit})", fontsize=8, color=MUTED)
        axis.set_zlabel(f"z ({unit})", fontsize=8, color=MUTED)
        axis.tick_params(colors=MUTED, labelsize=7)
        from matplotlib.ticker import MaxNLocator

        axis.zaxis.set_major_locator(MaxNLocator(3))
        if exaggeration > 1.0:
            title += f"\nvertical exaggeration x{exaggeration:.3g}"
        from matplotlib.cm import ScalarMappable

        bar = figure.colorbar(
            ScalarMappable(norm=norm, cmap=colormap), ax=axis, pad=0.10, fraction=0.035, shrink=0.75
        )
    bar.set_label(f"{spec.label} ({spec.unit})", color=MUTED, fontsize=8)
    bar.ax.tick_params(colors=MUTED, labelsize=8)
    bar.outline.set_edgecolor(AXIS)
    if _is_uniform(cells.compressed()):
        title += f"\nuniform field: {float(cells.compressed()[0]):.6g} {spec.unit}"
    axis.set_title(title, fontsize=10, color=INK, loc="left")
    try:
        figure.tight_layout()
    except Exception:  # 3D axes occasionally refuse tight_layout
        pass


def section_profiles(result: LCLResult, case_index: int = 0) -> dict[str, np.ndarray]:
    """Quantities averaged across the crack width, against the distance from the inlet."""

    import warnings

    geometry, settings = result.geometry, result.settings
    case = result.cases[case_index]
    along_x = settings.flow_axis == 0
    average_axis = 0 if along_x else 1  # numpy axis across the flow

    def from_inlet(line: np.ndarray) -> np.ndarray:
        return line if settings.flow_sign > 0 else line[::-1]

    def along(values: np.ndarray) -> np.ndarray:
        with warnings.catch_warnings():  # a fully closed section averages to NaN
            warnings.simplefilter("ignore", category=RuntimeWarning)
            return from_inlet(np.nanmean(values, axis=average_axis))

    nodes = geometry.x if along_x else geometry.y
    cells = geometry.x_cells if along_x else geometry.y_cells
    origin = nodes[0] if settings.flow_sign > 0 else nodes[-1]
    widths = (geometry.dy[:, None] if along_x else geometry.dx[None, :]) * np.ones(geometry.shape)
    flux = case.cell_fields["mass_flux_x" if along_x else "mass_flux_y"]
    section_flow = from_inlet(np.nansum(flux * widths, axis=average_axis)) * settings.flow_sign
    node_distance = from_inlet(np.abs(nodes - origin))
    cell_distance = from_inlet(np.abs(cells - origin))
    opening = np.where(geometry.open_cells, result.permeability.opening, np.nan)
    return {
        "node_distance": node_distance,
        "cell_distance": cell_distance,
        "pressure": along(case.node_fields["pressure"]),
        "temperature": along(case.node_fields["temperature"]),
        "speed": along(case.cell_fields["speed"]),
        "opening": along(opening),
        "section_mass_flow": section_flow,
    }


def draw_profiles(figure, result: LCLResult, case_index: int = 0) -> None:
    """Width-averaged pressure, temperature, velocity and section mass flow along the flow."""

    figure.clear()
    settings = result.settings
    case = result.cases[case_index]
    data = section_profiles(result, case_index)
    scale, unit = length_unit(result)
    length = float(result.summary["geometry"]["length_m"])
    axes = figure.subplots(2, 2, sharex=True)
    distance_nodes = data["node_distance"] * scale
    distance_cells = data["cell_distance"] * scale

    axis = axes[0, 0]
    axis.plot(distance_nodes, data["pressure"], color=SERIES[0], lw=2, label="LCL, width average")
    fraction = data["node_distance"] / length
    if settings.fluid == "ideal_gas":
        plate = np.sqrt(
            case.inlet_pressure**2
            + (case.outlet_pressure**2 - case.inlet_pressure**2) * fraction
        )
    else:
        plate = case.inlet_pressure + (case.outlet_pressure - case.inlet_pressure) * fraction
    axis.plot(distance_nodes, plate, color=SERIES[1], lw=1.4, ls="--", label="uniform opening")
    axis.set_ylabel("Pressure (Pa)")
    axis.legend(fontsize=7, frameon=False)

    axis = axes[0, 1]
    axis.plot(distance_nodes, data["temperature"], color=SERIES[1], lw=2)
    axis.set_ylabel("Temperature (K)")
    spread = float(np.nanmax(data["temperature"]) - np.nanmin(data["temperature"]))
    if spread < 1.0e-9:
        axis.set_ylim(settings.temperature - 1.0, settings.temperature + 1.0)
        axis.annotate(
            "isothermal",
            xy=(0.97, 0.9),
            xycoords="axes fraction",
            ha="right",
            fontsize=8,
            color=MUTED,
        )

    axis = axes[1, 0]
    axis.plot(distance_cells, data["speed"], color=SERIES[0], lw=2)
    axis.set_ylabel("Mean velocity (m/s)")
    axis.set_xlabel(f"Distance from the inlet ({unit})")

    axis = axes[1, 1]
    reference = float(case.summary["mass_flow_kg_s"])
    axis.plot(distance_cells, data["section_mass_flow"], color=SERIES[2], lw=2, label="cell fluxes")
    axis.axhline(reference, color=MUTED, lw=1.0, ls="--", label="inlet reaction")
    axis.set_ylabel("Section mass flow (kg/s)")
    axis.set_xlabel(f"Distance from the inlet ({unit})")
    if reference > 0.0:
        axis.set_ylim(0.0, 1.25 * max(reference, float(np.nanmax(data["section_mass_flow"]))))
    axis.legend(fontsize=7, frameon=False)

    for axis in axes.ravel():
        axis.grid(True, color=GRID, lw=0.6)
        axis.set_axisbelow(True)
        _style(axis)
    figure.suptitle(
        f"Profiles along the flow  ({_load_label(result, case_index)})",
        fontsize=10,
        color=INK,
        x=0.02,
        ha="left",
    )
    figure.tight_layout()


def draw_flow_curve(figure, result: LCLResult, case_index: int | None = None) -> None:
    """Mass flow and hydraulic opening against the inlet pressure."""

    figure.clear()
    settings = result.settings
    upper, lower = figure.subplots(2, 1, sharex=True, height_ratios=(3, 2))
    inlet = np.array([case.inlet_pressure for case in result.cases])
    flow = np.array([float(case.summary["mass_flow_kg_s"]) for case in result.cases])
    plate = np.array([float(case.summary["parallel_plate_mass_flow_kg_s"]) for case in result.cases])
    hydraulic = np.array([float(case.summary["hydraulic_opening_m"]) for case in result.cases]) * 1e6
    outlet = settings.outlet_pressure

    if not settings.thermal and not (settings.fluid == "incompressible" and settings.density is None):
        # The isothermal law is linear in the potential: draw the continuous curve.
        span = np.linspace(outlet, outlet + 1.15 * (inlet.max() - outlet), 200)
        drive = (span**2 - outlet**2) if settings.fluid == "ideal_gas" else (span - outlet)
        case_drive = (
            (inlet[0] ** 2 - outlet**2) if settings.fluid == "ideal_gas" else (inlet[0] - outlet)
        )
        upper.plot(span, flow[0] * drive / case_drive, color=SERIES[0], lw=2, label="LCL")
        upper.plot(
            span,
            plate[0] * drive / case_drive,
            color=SERIES[1],
            lw=1.4,
            ls="--",
            label="parallel plates at the mean vertical opening",
        )
        upper.plot(inlet, flow, "o", color=SERIES[0], ms=6, mec="#ffffff", mew=1.2)
    else:
        upper.plot(inlet, flow, "o-", color=SERIES[0], lw=2, ms=6, mec="#ffffff", mew=1.2, label="LCL")
        upper.plot(
            inlet,
            plate,
            "s--",
            color=SERIES[1],
            lw=1.4,
            ms=5,
            mec="#ffffff",
            label="parallel plates at the mean vertical opening",
        )
    if case_index is not None:
        upper.plot(
            inlet[case_index], flow[case_index], "o", ms=11, mfc="none", mec=INK, mew=1.2
        )
    upper.set_ylabel("Mass flow (kg/s)")
    upper.legend(fontsize=8, frameon=False, loc="upper left")
    upper.set_ylim(bottom=0.0)

    lower.plot(inlet, hydraulic, "o-", color=SERIES[2], lw=2, ms=6, mec="#ffffff", mew=1.2)
    lower.set_ylabel("Hydraulic opening (um)")
    lower.set_xlabel("Inlet pressure (Pa, absolute)")
    centre = float(np.mean(hydraulic))
    if np.ptp(hydraulic) < 1.0e-6 * max(centre, 1.0e-12):
        lower.set_ylim(centre * 0.9, centre * 1.1) if centre > 0.0 else lower.set_ylim(0.0, 1.0)
    for axis in (upper, lower):
        axis.grid(True, color=GRID, lw=0.6)
        axis.set_axisbelow(True)
        _style(axis)
    model = result.summary["model"]
    figure.suptitle(
        f"Flow curve  (plane = {model['plane']}, opening = {model['aperture']}, eta = {model['eta']})",
        fontsize=10,
        color=INK,
        x=0.02,
        ha="left",
    )
    figure.tight_layout()


def draw_eta(
    figure,
    settings: LCLSettings,
    *,
    openings: np.ndarray | None = None,
    table: EtaTable | None = None,
) -> None:
    """``eta(e)`` over the opening range, above the distribution of the cell openings.

    Position-dependent factors (expressions using ``x``, ``y`` or ``slope``) are
    drawn for ``x = y = slope = 0``.
    """

    figure.clear()
    sample = None if openings is None else np.asarray(openings, dtype=float)
    sample = None if sample is None else sample[np.isfinite(sample) & (sample > 0.0)]
    top = float(sample.max()) * 1.05 if sample is not None and sample.size else 5.0e-4
    curve = np.linspace(top * 1.0e-4, top, 400)
    mean = float(sample.mean()) if sample is not None and sample.size else float(curve.mean())
    eta_x, eta_y = evaluate_eta(settings, curve, table=table, e_mean=mean)
    if sample is not None and sample.size:
        upper, lower = figure.subplots(2, 1, sharex=True, height_ratios=(3, 1))
    else:
        upper, lower = figure.add_subplot(111), None
    upper.plot(curve * 1e6, eta_x, color=SERIES[0], lw=2, label="eta_x")
    if not np.allclose(eta_x, eta_y, equal_nan=True):
        upper.plot(curve * 1e6, eta_y, color=SERIES[1], lw=2, ls="--", label="eta_y")
        upper.legend(fontsize=7, frameon=False)
    upper.axhline(1.0, color=AXIS, lw=0.8)
    upper.set_ylabel("eta (-)")
    finite = np.concatenate((eta_x[np.isfinite(eta_x)], eta_y[np.isfinite(eta_y)]))
    upper.set_ylim(0.0, max(1.1, float(finite.max()) * 1.1) if finite.size else 1.1)
    upper.set_title(f"eta = {settings.eta}", fontsize=8, color=INK, loc="left")
    axes = [upper]
    if lower is not None:
        lower.hist(sample * 1e6, bins=40, color=SERIES[2], alpha=0.85)
        lower.set_ylabel("cells")
        lower.set_xlabel("Opening used by the law (um)")
        axes.append(lower)
    else:
        upper.set_xlabel("Opening used by the law (um)")
    for axis in axes:
        axis.grid(True, color=GRID, lw=0.6)
        axis.set_axisbelow(True)
        _style(axis)
    figure.tight_layout()


def draw_overview(figure, result: LCLResult, case_index: int = 0) -> None:
    """Pressure, temperature, velocity and opening maps of one load on one page."""

    import matplotlib
    from matplotlib import colors as mcolors

    figure.clear()
    geometry = result.geometry
    scale, unit = length_unit(result)
    axes = figure.subplots(2, 2)
    for axis, key in zip(axes.ravel(), ("pressure", "temperature", "speed", "e_n")):
        spec = FIELDS[key]
        raw, location = field_values(result, key, case_index)
        cells = np.ma.masked_invalid(_cell_values(np.asarray(raw, float) * spec.scale, location))
        cells = np.ma.masked_where(~geometry.open_cells, cells)
        low, high = _color_limits(cells.compressed(), spec.signed)
        colormap = matplotlib.colormaps[spec.cmap].copy()
        colormap.set_bad(CLOSED)
        axis.set_facecolor(CLOSED)
        mesh = axis.pcolormesh(
            geometry.x * scale,
            geometry.y * scale,
            cells,
            cmap=colormap,
            norm=mcolors.Normalize(low, high),
            shading="flat",
            rasterized=True,
        )
        if key == "speed":
            _streamlines(axis, result, case_index, scale)
        axis.set_xlim(geometry.x[0] * scale, geometry.x[-1] * scale)
        axis.set_ylim(geometry.y[0] * scale, geometry.y[-1] * scale)
        axis.set_aspect("equal")
        axis.set_xlabel(f"x ({unit})")
        axis.set_ylabel(f"y ({unit})")
        label = f"{spec.label} ({spec.unit})"
        if _is_uniform(cells.compressed()):
            label += f": uniform, {float(cells.compressed()[0]):.6g}"
        axis.set_title(label, fontsize=9, color=INK, loc="left")
        _style(axis)
        bar = figure.colorbar(mesh, ax=axis, pad=0.03, fraction=0.046)
        bar.ax.tick_params(colors=MUTED, labelsize=7)
        bar.outline.set_edgecolor(AXIS)
    case = result.cases[case_index]
    figure.suptitle(
        f"Local cubic law  ({_load_label(result, case_index)}):  "
        f"mass flow {float(case.summary['mass_flow_kg_s']):.4e} kg/s,  "
        f"hydraulic opening {float(case.summary['hydraulic_opening_m']) * 1e6:.4g} um",
        fontsize=10,
        color=INK,
        x=0.02,
        ha="left",
    )
    figure.tight_layout()


def save_standard_figures(result: LCLResult, directory: Path, *, dpi: int = 160) -> dict[str, Path]:
    """Write the PNG figures of the last load; returns ``{name: path}``."""

    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    last = len(result.cases) - 1
    jobs = {
        "overview": lambda figure: draw_overview(figure, result, last),
        "pressure": lambda figure: draw_field(figure, result, "pressure", last),
        "temperature": lambda figure: draw_field(
            figure, result, "temperature", last, streamlines=False
        ),
        "velocity": lambda figure: draw_field(figure, result, "speed", last),
        "velocity_3d": lambda figure: draw_field(figure, result, "speed", last, view="surface"),
        "opening": lambda figure: draw_field(figure, result, "e_n", last),
        "eta": lambda figure: draw_field(figure, result, "eta_x", last),
        "profiles": lambda figure: draw_profiles(figure, result, last),
        "flow_curve": lambda figure: draw_flow_curve(figure, result),
    }
    written: dict[str, Path] = {}
    for name, draw in jobs.items():
        figure = Figure(figsize=(11.0, 8.0) if name == "overview" else (8.6, 6.2))
        FigureCanvasAgg(figure)
        draw(figure)
        path = directory / f"lcl_{name}.png"
        figure.savefig(path, dpi=dpi, facecolor="#ffffff")
        written[name] = path
    return written


def format_summary(result: LCLResult, case_index: int | None = None) -> str:
    """Plain-text digest of a result (and of one load when ``case_index`` is given)."""

    summary = result.summary
    model, grid, geometry = summary["model"], summary["grid"], summary["geometry"]
    backend = summary.get("backend", {"name": "python"})
    lines = [
        "MODEL",
        f"  plane            {model['plane']}",
        f"  opening          {model['aperture']}",
        f"  eta              {model['eta']}",
    ]
    if summary["eta"]["anisotropic"]:
        lines += [f"  eta_x            {model['eta_x']}", f"  eta_y            {model['eta_y']}"]
    lines += [
        f"  eta range        {summary['eta']['min']:.4g} to {summary['eta']['max']:.4g}",
        f"  fluid            {model['fluid']}"
        + (" + thermal entry" if model["thermal_coupling"] else ""),
        f"  flow direction   {model['flow_direction']}",
        f"  solver           {'Cast3M' if backend.get('name') == 'castem' else 'built-in (Python)'}",
    ]
    if backend.get("name") == "castem":
        lines.append(
            f"  Cast3M vs Python {float(backend['relative_difference_to_python']):.2e} "
            "(relative, conductance)"
        )
    lines += [
        "",
        "GRID AND GEOMETRY",
        f"  cells            {grid['cells_x']} x {grid['cells_y']} (refinement {grid['refinement']})",
        f"  open cells       {grid['open_cells']} ({100.0 * grid['open_area_fraction']:.4g} % "
        "of the area)",
        f"  length x width   {geometry['length_m']:.6g} m x {geometry['width_m']:.6g} m",
        f"  mean e_z         {geometry['mean_vertical_opening_m'] * 1e6:.5g} um",
        f"  mean e_n         {geometry['mean_normal_gap_m'] * 1e6:.5g} um",
        f"  rms slope        {geometry['rms_slope']:.4g}",
        "",
        "RESULT",
        f"  conductance      {summary['conductance_m3']:.6e} m3",
        f"  hydraulic e_h    {summary['geometric_hydraulic_opening_m'] * 1e6:.5g} um",
    ]
    cases = result.cases if case_index is None else [result.cases[case_index]]
    for case in cases:
        data = case.summary
        lines += [
            "",
            f"LOAD  P_in = {case.inlet_pressure:.6g} Pa,  P_out = {case.outlet_pressure:.6g} Pa",
            f"  mass flow        {float(data['mass_flow_kg_s']):.6e} kg/s",
            f"  per unit width   {float(data['mass_flow_per_width_kg_m_s']):.6e} kg/(m s)",
            f"  hydraulic e_h    {float(data['hydraulic_opening_m']) * 1e6:.5g} um",
            f"  vs plates (e_z)  {float(data['flow_ratio_to_parallel_plates']):.4g}",
            f"  bulk Re          {float(data['bulk_reynolds']):.4g}",
            f"  max velocity     {float(data['max_speed_m_s']):.4g} m/s",
        ]
        if "max_mach" in data:
            lines.append(f"  max Mach         {float(data['max_mach']):.3g}")
        if "outlet_mixing_temperature_K" in data:
            lines += [
                f"  T inlet          {float(data['inlet_temperature_K']):.6g} K",
                f"  T outlet (mixed) {float(data['outlet_mixing_temperature_K']):.6g} K",
                f"  entry length     {float(data['thermal_entry_length_m']) * 1e3:.4g} mm",
                f"  wall heat rate   {float(data['wall_heat_rate_W']):.4g} W",
            ]
        lines.append(f"  mass balance     {float(data['mass_balance_error']):.1e}")
    if summary["warnings"]:
        lines += ["", "WARNINGS"] + [f"  - {message}" for message in summary["warnings"]]
    return "\n".join(lines) + "\n"
