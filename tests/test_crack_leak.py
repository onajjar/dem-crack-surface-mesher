"""The ``crack-leak`` command: from a crack to its leak in one call."""

from __future__ import annotations

import base64
import csv
import json
import subprocess
import sys
import xml.etree.ElementTree as ET
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from dem_crack_mesher import cli
from dem_crack_mesher.flow import crack_leak
from dem_crack_mesher.flow.crack_gap3d import solve_crack_gap3d
from dem_crack_mesher.flow.lcl_flow import LCLSettings, solve_lcl

ROOT = Path(__file__).resolve().parents[1]
SIMPLE = ROOT / "examples" / "deap" / "1_simple"
LOW, HIGH = 101325.0, 501325.0
MU, RT = 1.831e-5, 287.05 * 298.15
GAP, LENGTH, WIDTH = 5.0e-5, 0.1, 0.04


def write_surface(folder, opening, x=None, y=None):
    """Four CSV files of a flat crack whose vertical opening is ``opening`` (ny, nx)."""

    ny, nx = opening.shape
    x = np.linspace(0.0, WIDTH, nx) if x is None else x
    y = np.linspace(0.0, LENGTH, ny) if y is None else y
    grids = (*np.meshgrid(x, y), -opening / 2, opening / 2)
    paths = [folder / f"{name}.csv" for name in ("x", "y", "zmin", "zmax")]
    for path, grid in zip(paths, grids, strict=True):
        np.savetxt(path, grid, delimiter=",", fmt="%.17g")
    return [str(path) for path in paths]


def simple_csvs():
    reference = SIMPLE / "reference"
    names = ("xrange", "yrange", "zfit_zmin", "zfit_zmax")
    return [str(next(reference.glob(f"{name}*.csv"))) for name in names]


def run(tmp_path, capsys, *arguments, expected=0):
    """Exit code checked, summary JSON and the printed text."""

    output = tmp_path / "leak"
    code = crack_leak.main([*map(str, arguments), "--output", str(output)])
    captured = capsys.readouterr()
    assert code == expected, captured.err
    if expected == 2:
        return captured.err
    text = (output / "leak_summary.json").read_text(encoding="utf-8")
    return json.loads(text), captured.out, output


def vtu_arrays(path):
    """Decode the inline binary arrays of a .vtu file."""

    kinds = {"Float64": "<f8", "Int64": "<i8", "UInt8": "u1"}
    piece = ET.parse(path).getroot().find("UnstructuredGrid/Piece")
    arrays = {}
    for item in piece.iter("DataArray"):
        raw = base64.b64decode(item.text)
        size = int(np.frombuffer(raw[:8], "<u8")[0])
        assert size == len(raw) - 8
        values = np.frombuffer(raw[8:], kinds[item.get("type")])
        columns = int(item.get("NumberOfComponents", 1))
        arrays[item.get("Name")] = values.reshape(-1, columns) if columns > 1 else values
    return piece, arrays


def vtu_globals(path):
    """Single values of a .vtu file that belong to the whole crack."""

    items = ET.parse(path).getroot().findall("UnstructuredGrid/FieldData/DataArray")
    return {
        item.get("Name"): float(np.frombuffer(base64.b64decode(item.text)[8:], "<f8")[0])
        for item in items
    }


# ------------------------------------------------------------------ existing behaviour
def test_the_command_is_added_and_the_others_are_unchanged():
    assert cli.COMMANDS["crack-leak"][0] == "dem_crack_mesher.flow.crack_leak"
    others = {name: module for name, (module, _) in cli.COMMANDS.items() if name != "crack-leak"}
    assert others == {
        "workbench": "dem_crack_mesher.app.castem_pipeline_gui_scientific",
        "headless": "dem_crack_mesher.app.castem_pipeline_headless",
        "lcl-results": "dem_crack_mesher.app.lcl_gui",
        "lcl-flow": "dem_crack_mesher.flow.lcl_flow",
        "lcl-castem-deck": "dem_crack_mesher.flow.lcl_castem",
        "openfoam-export": "dem_crack_mesher.flow.openfoam_export",
        "openfoam-run": "dem_crack_mesher.flow.openfoam_runner",
        "deap-fit": "dem_crack_mesher.surface.deap_crack_surface",
        "castem-gui": "dem_crack_mesher.castem.castem_workflow",
    }
    assert cli.WORKBENCH == others["workbench"]
    assert cli.ALIASES == {"baseline-gui": "castem-gui"}


def test_the_lcl_solver_still_reports_the_sealed_simple_crack_as_closed():
    grids = [np.loadtxt(path, delimiter=",") for path in simple_csvs()]
    result = solve_lcl(*grids, LCLSettings())
    assert LCLSettings().inlet_pressure == "111325.0"
    assert result.cases[0].summary["mass_flow_kg_s"] == 0.0


# ------------------------------------------------------------------ four CSV files
def test_flat_plates_give_the_cubic_law_and_all_files(tmp_path, capsys):
    paths = write_surface(tmp_path, np.full((21, 5), GAP))
    summary, printed, output = run(tmp_path, capsys, *paths, "--inlet-pressure", LOW + 100.0)
    exact = WIDTH * GAP**3 * ((LOW + 100.0) ** 2 - LOW**2) / (24.0 * MU * RT * LENGTH)
    (case,) = summary["cases"]
    assert case["mass_flow_out_kg_s"] == pytest.approx(exact, rel=1.0e-4)
    assert case["mass_flow_in_kg_s"] == pytest.approx(exact, rel=1.0e-4)
    assert case["max_reynolds"] == pytest.approx(2.0 * exact / WIDTH / MU, rel=1.0e-3)
    assert case["solution"] == "complete" and case["turning_share"] == 1.0
    assert case["choked"] is False and case["warnings"] == []
    assert summary["outlet_pressure_Pa"] == LOW and summary["flow_direction"] == "+y"
    assert summary["geometry"]["void_volume_m3"] == pytest.approx(WIDTH * LENGTH * GAP)
    assert summary["repair_sealed_edges"] == {"requested": False, "reopened": []}
    assert "kg/s" in printed and f"{case['mass_flow_out_kg_s']:.4e}" in printed
    assert "WARNING" not in printed
    assert sorted(path.name for path in output.iterdir()) == ["leak_faces_0001.vtu",
                                                             "leak_summary.json"]


def test_several_pressures_choke_at_the_top(tmp_path, capsys):
    paths = write_surface(tmp_path, np.full((41, 3), 1.5e-4), y=np.linspace(0.0, 0.01, 41))
    summary, printed, output = run(
        tmp_path, capsys, *paths, "--solver", "network",
        "--inlet-pressure", f"{LOW + 1.0e4},{HIGH}",
    )
    slow, fast = summary["cases"]
    assert (slow["choked"], fast["choked"]) == (False, True)
    assert fast["max_mach"] == pytest.approx(fast["mach_limit"], rel=1.0e-3)
    assert fast["max_mach"] < 1.0
    assert fast["faces_file"] == "leak_faces_0002.vtu" and (output / fast["faces_file"]).is_file()
    rows = [line.split() for line in printed.splitlines() if line.strip().startswith("501325")]
    assert len(rows) == 1 and "yes," in rows[0]


@pytest.mark.parametrize("arguments", [("--direction", "-y"), ("--direction=-y",)])
def test_the_minus_direction_needs_no_special_writing(tmp_path, capsys, arguments):
    opening = np.full((21, 5), GAP)
    opening[0] *= 1.2  # wide at y = 0: the pressure there is the outlet one
    summary, _, output = run(
        tmp_path, capsys, *write_surface(tmp_path, opening), *arguments, "--fields", "both"
    )
    assert summary["flow_direction"] == "-y"
    with (output / "leak_faces_0001.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 80
    first, last = rows[0], rows[-1]
    assert float(first["center_y_m"]) < float(last["center_y_m"])
    assert float(first["pressure_Pa"]) < float(last["pressure_Pa"])
    assert all(float(row["mass_flux_y_kg_s_m"]) < 0.0 for row in rows)
    assert float(first["mach"]) > float(last["mach"]) > 0.0


def test_the_vtu_file_holds_the_mesh_and_the_face_fields(tmp_path, capsys):
    opening = np.full((9, 5), GAP)
    opening[3:5, 1:3] = 0.0
    _, _, output = run(
        tmp_path, capsys, *write_surface(tmp_path, opening), "--solver", "network",
        "--fields", "both",
    )
    piece, arrays = vtu_arrays(output / "leak_faces_0001.vtu")
    assert (piece.get("NumberOfPoints"), piece.get("NumberOfCells")) == ("45", "32")
    assert arrays["Points"].shape == (45, 3)
    assert np.array_equal(arrays["offsets"], 4 * np.arange(1, 33))
    assert set(arrays["types"]) == {9}
    assert arrays["mass_flux_kg_s_m"].shape == (32, 3)
    closed = arrays["gap_m"] == 0.0
    assert closed.sum() == 1
    assert np.isnan(arrays["pressure_Pa"][closed]).all()
    assert np.isfinite(arrays["pressure_Pa"][~closed]).all()
    with (output / "leak_faces_0001.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert [float(row["mach"]) for row in rows] == pytest.approx(arrays["mach"])
    assert sum(row["pressure_Pa"] == "" for row in rows) == 1


def test_equal_pressures_give_no_flow_and_are_not_called_blocked(tmp_path, capsys):
    paths = write_surface(tmp_path, np.full((5, 5), GAP))
    summary, _, _ = run(tmp_path, capsys, *paths, "--inlet-pressure", LOW)
    assert summary["cases"][0]["mass_flow_out_kg_s"] == 0.0
    assert summary["cases"][0]["solution"] == "complete"


# ------------------------------------------------------------------ holes
def test_a_hole_is_closed_or_at_a_pressure(tmp_path, capsys):
    paths = write_surface(tmp_path, np.full((21, 9), GAP))
    hole = ("--hole", WIDTH / 2, LENGTH / 2, 0.008)
    without, _, _ = run(tmp_path, capsys, *paths)
    closed, _, _ = run(tmp_path, capsys, *paths, *hole)
    fed, printed, output = run(tmp_path, capsys, *paths, *hole, "701325")
    flows = [item["cases"][0]["mass_flow_out_kg_s"] for item in (without, closed, fed)]
    assert flows[1] < 0.9 * flows[0] < flows[2]
    assert closed["holes"][0]["state"] == "closed"
    assert closed["cases"][0]["hole_mass_flow_kg_s"] == {}
    assert fed["holes"][0]["pressure_Pa"] == 701325.0
    case = fed["cases"][0]
    into = case["hole_mass_flow_kg_s"]["1"]
    assert into > 0.0 and "hole 1" in printed
    assert case["mass_flow_in_kg_s"] + into == pytest.approx(case["mass_flow_out_kg_s"])
    _, arrays = vtu_arrays(output / "leak_faces_0001.vtu")
    assert set(arrays["types"]) == {5}  # the mesh around a hole is made of triangles


def test_negative_coordinates_are_read_as_numbers(tmp_path, capsys):
    paths = write_surface(tmp_path, np.full((21, 9), GAP), x=np.linspace(-0.04, 0.0, 9))
    summary, _, _ = run(tmp_path, capsys, *paths, "--hole", "-2e-2", "0.05", "0.005", "closed")
    assert summary["holes"][0]["x_m"] == -0.02


# ------------------------------------------------------------------ sealed edges
def test_the_sealed_simple_surface_gives_zero_with_a_hint_and_the_repair_opens_it(
    tmp_path, capsys
):
    summary, printed, _ = run(tmp_path, capsys, *simple_csvs())
    assert summary["cases"][0]["mass_flow_out_kg_s"] == 0.0
    assert summary["cases"][0]["solution"] == "no open path"
    assert "--repair-sealed-edges" in printed and "WARNING" in printed
    summary, printed, _ = run(tmp_path, capsys, *simple_csvs(), "--repair-sealed-edges")
    assert summary["cases"][0]["mass_flow_out_kg_s"] > 0.01
    lines = summary["repair_sealed_edges"]["reopened"]
    assert [(line["line"], line["index"], line["points"]) for line in lines] == [
        ("row", 1, 20), ("column", 1, 20)
    ]
    assert [line["coordinate_m"] for line in lines] == [0.0, 0.0]
    assert "row 1 (y = 0 m, 20 points)" in printed
    assert "column 1 (x = 0 m, 20 points)" in printed


def test_the_repair_leaves_contact_and_a_crack_that_ends_inside_alone(tmp_path, capsys):
    opening = np.full((9, 7), GAP)
    opening[4, 2] = 0.0  # contact inside
    opening[:, 0] = 0.0  # sealed column
    opening[:, 5:] = 0.0  # two closed columns: the crack ends before the grid
    opening[0, :3] = 0.0  # a partly closed row is contact
    x, y = np.arange(7.0), np.arange(9.0)
    walls = (-opening / 2, opening / 2)
    repaired, reopened, left = crack_leak.reopen_closed_edge_lines(x, y, *walls)
    expected = opening.copy()
    expected[:, 0] = opening[:, 1]
    assert np.array_equal(repaired - walls[0], expected)
    assert [(line["line"], line["index"]) for line in reopened] == [("column", 1)]
    assert len(left) == 1 and "2" in left[0] and "column" in left[0]


def test_a_fully_closed_crack_is_not_opened_by_the_repair(tmp_path, capsys):
    paths = write_surface(tmp_path, np.zeros((5, 5)))
    summary, _, _ = run(tmp_path, capsys, *paths, "--repair-sealed-edges")
    assert summary["cases"][0]["mass_flow_out_kg_s"] == 0.0
    assert summary["repair_sealed_edges"]["reopened"] == []


# ------------------------------------------------------------------ DEAP folder
def test_a_deap_folder_goes_straight_to_the_leak(tmp_path, capsys):
    summary, printed, output = run(
        tmp_path, capsys, "--deap", SIMPLE / "results", "--step", 10,
        "--inlet-pressure", LOW + 5.0, "--direction", "+x", "--repair-sealed-edges",
    )
    assert summary["input"]["kind"] == "deap" and summary["input"]["time_step"] == 10
    assert summary["geometry"]["broken_faces"] == 90
    assert summary["cases"][0]["mass_flow_out_kg_s"] > 0.0
    assert summary["repair_sealed_edges"]["reopened"] == []
    assert "nothing to reopen" in printed
    assert (output / "leak_faces_0001.vtu").is_file()


# ------------------------------------------------------------------ which solver
def folded_surface(folder):
    """A sheet with a fold along x and a gap that varies over it."""

    x, y = np.linspace(0.0, WIDTH, 7), np.linspace(0.0, LENGTH, 13)
    opening = GAP * (1.0 + 0.3 * np.sin(200.0 * x)[None, :] * np.cos(90.0 * y)[:, None])
    middle = 0.4 * np.abs(y - 0.05)[:, None] * np.ones(7)
    grids = (*np.meshgrid(x, y), middle - opening / 2, middle + opening / 2)
    paths = [folder / f"{name}.csv" for name in ("x", "y", "zmin", "zmax")]
    for path, grid in zip(paths, grids, strict=True):
        np.savetxt(path, grid, delimiter=",", fmt="%.17g")
    return [str(path) for path in paths], grids


def face_rows(output):
    with (output / "leak_faces_0001.csv").open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def test_one_sheet_uses_the_3d_solver_and_says_why(tmp_path, capsys):
    paths, grids = folded_surface(tmp_path)
    summary, printed, _ = run(tmp_path, capsys, *paths)
    direct = solve_crack_gap3d(*grids)
    (case,) = summary["cases"]
    assert case["solver"] == "3d" and case["solution"] == "complete"
    assert case["mass_flow_out_kg_s"] == pytest.approx(direct.mass_flow_out_kg_s, rel=1.0e-9)
    assert case["max_mach"] == direct.max_mach and case["max_reynolds"] == direct.max_reynolds
    assert summary["solver"]["requested"] == "auto" and summary["solver"]["used"] == ["3d"]
    assert "single sheet" in summary["solver"]["reason"]
    assert "Solver: 3d" in printed and "single sheet" in printed


def test_the_solver_can_be_chosen_and_both_write_the_same_fields(tmp_path, capsys):
    paths, _ = folded_surface(tmp_path)
    found = {}
    for solver in ("3d", "network"):
        summary, printed, output = run(
            tmp_path, capsys, *paths, "--solver", solver, "--fields", "both"
        )
        assert summary["cases"][0]["solver"] == solver and f"Solver: {solver}" in printed
        _, arrays = vtu_arrays(output / "leak_faces_0001.vtu")
        found[solver] = (summary, arrays, face_rows(output))
    (one, fields, rows), (two, others, other_rows) = found["3d"], found["network"]
    assert set(one) == set(two) and set(one["cases"][0]) == set(two["cases"][0])
    assert set(fields) == set(others) and rows[0].keys() == other_rows[0].keys()
    assert np.array_equal(fields["connectivity"], others["connectivity"])
    assert fields["pressure_Pa"] == pytest.approx(others["pressure_Pa"], rel=0.03)
    assert fields["mach"] == pytest.approx(others["mach"], rel=0.2)
    assert fields["mass_flux_kg_s_m"][:, 1] == pytest.approx(
        others["mass_flux_kg_s_m"][:, 1], rel=0.15
    )
    assert one["cases"][0]["mass_flow_out_kg_s"] == pytest.approx(
        two["cases"][0]["mass_flow_out_kg_s"], rel=0.05
    )


@pytest.mark.parametrize("direction", ["+y", "-y", "+x", "-x"])
def test_the_3d_faces_lie_where_the_crack_has_them(tmp_path, capsys, direction):
    paths, grids = folded_surface(tmp_path)
    summary, _, output = run(
        tmp_path, capsys, *paths, "--solver", "3d", "--direction", direction, "--fields", "csv"
    )
    axis, count = direction[1], (12, 6)
    values = {
        name: np.array([float(row[name]) for row in face_rows(output)]).reshape(count)
        for name in ("center_x_m", "center_y_m", "gap_m", "pressure_Pa", "mass_flux_x_kg_s_m",
                     "mass_flux_y_kg_s_m", "area_m2")
    }
    flux = values[f"mass_flux_{axis}_kg_s_m"] * (1.0 if direction[0] == "+" else -1.0)
    assert (flux > 0.0).all()
    along = 0 if axis == "y" else 1
    slope = np.diff(values["pressure_Pa"], axis=along)
    assert (slope < 0.0).all() if direction[0] == "+" else (slope > 0.0).all()
    # the flow through every cut across the crack is the leak
    # the sheet rises by 0.4 along y: its width across x, or its flux along y, is 1 / cos larger
    step = np.diff(grids[along].mean(axis=along)) * np.hypot(1.0, 0.4)
    cut = (flux * (step[None, :] if along == 0 else step[:, None])).sum(axis=1 - along)
    assert cut == pytest.approx(summary["cases"][0]["mass_flow_out_kg_s"], rel=0.03)


def test_descending_axes_give_the_same_faces(tmp_path, capsys):
    paths, grids = folded_surface(tmp_path)
    _, _, output = run(tmp_path, capsys, *paths, "--fields", "csv")

    def place(row):
        return round(float(row["center_x_m"]), 6), round(float(row["center_y_m"]), 6)

    before = {place(row): row for row in face_rows(output)}
    for path, grid in zip(paths, grids, strict=True):
        np.savetxt(path, grid[::-1, ::-1], delimiter=",", fmt="%.17g")
    _, _, output = run(tmp_path, capsys, *paths, "--fields", "csv")
    for row in face_rows(output):
        old = before[place(row)]
        assert float(row["pressure_Pa"]) == pytest.approx(float(old["pressure_Pa"]))


def test_a_crack_the_3d_solver_cannot_take_goes_to_the_network_solver(tmp_path, capsys):
    paths = write_surface(tmp_path, np.full((21, 9), GAP))
    hole = ("--hole", WIDTH / 2, LENGTH / 2, 0.008)
    summary, printed, _ = run(tmp_path, capsys, *paths, *hole)
    assert summary["cases"][0]["solver"] == "network" and "hole" in summary["solver"]["reason"]
    assert "Solver: network" in printed
    assert "hole" in run(tmp_path, capsys, *paths, *hole, "--solver", "3d", expected=2)
    raw = ("--deap", SIMPLE / "results", "--step", 10)
    summary, _, _ = run(tmp_path, capsys, *raw, "--inlet-pressure", LOW + 5.0)
    assert summary["cases"][0]["solver"] == "network" and "raw" in summary["solver"]["reason"]
    assert "raw" in run(tmp_path, capsys, *raw, "--solver", "3d", expected=2)


@pytest.mark.parametrize("asked", ["auto", "3d"])
@pytest.mark.parametrize("failure", ["unconverged", "breakdown"])
def test_a_failed_3d_run_falls_back_with_a_warning(tmp_path, capsys, monkeypatch, asked, failure):
    solve = crack_leak.solve_crack_gap3d

    def failing(*arguments, **options):
        if failure == "breakdown":
            raise RuntimeError("crack_gap3d: the iteration broke down three times")
        return replace(solve(*arguments, **options), converged=False, warnings=["spread 1e-2"])

    monkeypatch.setattr(crack_leak, "solve_crack_gap3d", failing)
    paths, _ = folded_surface(tmp_path)
    summary, printed, _ = run(tmp_path, capsys, *paths, "--solver", asked)
    network, _, _ = run(tmp_path, capsys, *paths, "--solver", "network")
    (case,) = summary["cases"]
    assert case["solver"] == "network" and case["converged"] is True
    assert case["mass_flow_out_kg_s"] == network["cases"][0]["mass_flow_out_kg_s"]
    warning = next(line for line in printed.splitlines() if line.startswith("WARNING"))
    assert "3D solver" in warning
    assert warning.startswith("WARNING at 501325 Pa") and "network solver" in warning
    assert ("broke down" if failure == "breakdown" else "spread 1e-2") in warning
    assert summary["solver"]["used"] == ["network"]


def test_supersonic_air_inside_the_crack_is_not_taken_from_the_3d_solver(
    tmp_path, capsys, monkeypatch
):
    solve = crack_leak.solve_crack_gap3d
    monkeypatch.setattr(
        crack_leak, "solve_crack_gap3d", lambda *a: replace(solve(*a), max_mach=1.11)
    )
    paths, _ = folded_surface(tmp_path)
    summary, printed, _ = run(tmp_path, capsys, *paths)
    assert summary["cases"][0]["solver"] == "network" and summary["cases"][0]["max_mach"] < 1.0
    assert "Mach 1.11" in printed


def test_gaps_too_small_for_the_3d_solver_are_not_reported_as_closed(tmp_path, capsys):
    paths = write_surface(tmp_path, np.full((9, 5), 8.0e-7))
    summary, printed, _ = run(tmp_path, capsys, *paths)
    (case,) = summary["cases"]
    assert case["solver"] == "network" and case["mass_flow_out_kg_s"] > 0.0
    assert "1 um" in printed


def test_a_pressure_the_3d_solver_refuses_goes_to_the_network_solver(tmp_path, capsys):
    paths = write_surface(tmp_path, np.full((5, 5), GAP))
    summary, printed, _ = run(tmp_path, capsys, *paths, "--inlet-pressure", f"{LOW},{HIGH}")
    assert [case["solver"] for case in summary["cases"]] == ["network", "3d"]
    assert summary["solver"]["used"] == ["network", "3d"]
    rows = [line for line in printed.splitlines() if line.strip().startswith(("101325 ", "501325 "))]
    assert "network" in rows[0] and "3d" in rows[1]


@pytest.mark.parametrize("solver", ["3d", "network"])
def test_a_reservoir_inlet_loses_the_dynamic_head(tmp_path, capsys, solver):
    paths = write_surface(tmp_path, np.full((21, 3), 1.5e-4), y=np.linspace(0.0, 0.01, 21))
    flows = {}
    for inlet in ("static", "reservoir"):
        summary, printed, _ = run(tmp_path, capsys, *paths, "--solver", solver, "--inlet", inlet)
        assert summary["inlet_condition"] == inlet and inlet in printed
        assert (summary["entrance_loss"], summary["exit_loss"]) == (0.0, 1.0)
        flows[inlet] = summary["cases"][0]["mass_flow_out_kg_s"]
    default, _, _ = run(tmp_path, capsys, *paths, "--solver", solver)
    assert default["inlet_condition"] == "static"
    assert default["cases"][0]["mass_flow_out_kg_s"] == flows["static"]
    assert 0.80 * flows["static"] < flows["reservoir"] < 0.99 * flows["static"]


def test_partial_choking_means_the_same_for_both_solvers(tmp_path, capsys):
    opening = np.full((21, 9), 1.5e-4) * np.linspace(0.1, 1.0, 9)[None, :]
    paths = write_surface(tmp_path, opening, y=np.linspace(0.0, 0.01, 21))
    for solver in ("3d", "network"):
        summary, printed, _ = run(
            tmp_path, capsys, *paths, "--solver", solver, "--inlet-pressure", "251325,801325"
        )
        partly, fully = summary["cases"]
        assert partly["choked_outlet_fraction"] == pytest.approx(0.5, abs=0.1)
        assert (partly["choked"], fully["choked"]) == (False, True)
        assert partly["choked_where"] == fully["choked_where"] == "outlet"
        assert partly["choked_share"] == pytest.approx(partly["choked_outlet_fraction"], rel=1.0e-3)
        assert partly["choked_inside_share"] == 0.0
        assert "partly, outlet" in printed and "yes, outlet" in printed
        assert "over part of its length" in partly["warnings"][-1]


def throat_surface(folder):
    """Flat plates with a narrow section across the whole width, half way."""

    y = np.linspace(0.0, 0.05, 51)
    gap = 1.5e-4 * (1.0 - 0.6 * np.exp(-(((y - 0.025) / 0.004) ** 2)))
    return write_surface(folder, gap[:, None] * np.ones(3), x=np.linspace(0.0, 0.002, 3), y=y)


@pytest.mark.parametrize("solver", ["3d", "network"])
def test_choking_inside_the_crack_is_reported_with_its_place(tmp_path, capsys, solver):
    summary, printed, output = run(
        tmp_path, capsys, *throat_surface(tmp_path), "--solver", solver,
        "--inlet-pressure", f"{LOW + 1.0e4},{HIGH}",
    )
    slow, fast = summary["cases"]
    assert fast["solver"] == solver
    assert slow["choked"] is False and slow["choked_where"] == ""
    assert slow["choked_share"] == slow["choked_inside_share"] == 0.0
    assert fast["choked_where"] == "inside" and fast["choked_outlet_fraction"] == 0.0
    row = next(line for line in printed.splitlines() if line.strip().startswith("501325 "))
    if solver == "3d":
        assert fast["choked"] is True and "yes, inside" in row
        assert fast["choked_share"] == pytest.approx(1.0, abs=0.01)
        assert fast["choked_inside_share"] == pytest.approx(1.0, abs=0.01)
    else:  # its flow still follows the outlet pressure a little; the share is not known
        assert fast["choked_share"] is None and "partly, inside" in row
    for number, case in enumerate((slow, fast), start=1):
        found = vtu_globals(output / f"leak_faces_{number:04d}.vtu")
        shares = {
            "choked_share": case["choked_share"],
            "choked_inside_share": case["choked_inside_share"],
            "choked_outlet_share": case["choked_outlet_fraction"],
        }
        expected = {name: np.nan if value is None else value for name, value in shares.items()}
        assert found == pytest.approx(expected, nan_ok=True)


@pytest.mark.parametrize(("share", "all_of_it"), [(0.03, False), (0.4, False), (1.0, True)])
def test_the_share_choked_inside_is_reported_as_the_3d_solver_gives_it(
    tmp_path, capsys, monkeypatch, share, all_of_it
):
    solve = crack_leak.solve_crack_gap3d
    monkeypatch.setattr(
        crack_leak, "solve_crack_gap3d",
        lambda *a: replace(solve(*a), choked=True, choked_inside=share, choked_share=share),
    )
    paths, _ = folded_surface(tmp_path)
    summary, printed, _ = run(tmp_path, capsys, *paths)
    (case,) = summary["cases"]
    assert (case["choked"], case["choked_where"]) == (all_of_it, "inside")
    assert case["choked_share"] == case["choked_inside_share"] == share
    assert ("yes, inside" if all_of_it else "partly, inside") in printed


@pytest.mark.parametrize("solver", ["3d", "network"])
def test_fold_losses_are_on_and_can_be_left_out(tmp_path, capsys, solver):
    paths, grids = folded_surface(tmp_path)
    flows = {}
    for option in ((), ("--no-bend-losses",)):
        summary, printed, _ = run(tmp_path, capsys, *paths, "--solver", solver, *option)
        assert summary["bend_losses"] is not bool(option)
        assert ("without the pressure loss at folds" in printed) == bool(option)
        flows[bool(option)] = summary["cases"][0]["mass_flow_out_kg_s"]
    assert 0.9 * flows[True] < flows[False] < 0.9999 * flows[True]
    if solver == "3d":
        without = solve_crack_gap3d(*grids, bend_losses=False).mass_flow_out_kg_s
        assert flows[True] == pytest.approx(without, rel=1.0e-9)


def test_the_3d_solver_says_how_much_of_the_crack_it_leaves_out(tmp_path, capsys):
    opening = np.full((9, 5), GAP)
    opening[4, 2] = 0.0  # one point of contact: the four cells around it are closed
    summary, _, _ = run(tmp_path, capsys, *write_surface(tmp_path, opening))
    (case,) = summary["cases"]
    # each face is split in four along the flow; the part that touches the contact is closed
    assert case["solver"] == "3d" and "leaves out 3 %" in case["warnings"][0]


# ------------------------------------------------------------------ honest reporting
def with_result(monkeypatch, **changes):
    solve = crack_leak.solve_network_flow
    monkeypatch.setattr(
        crack_leak, "solve_network_flow", lambda *a: replace(solve(*a), **changes)
    )


def test_a_partial_turning_term_is_never_shown_as_complete(tmp_path, capsys, monkeypatch):
    with_result(monkeypatch, turning_share=0.62, warnings=["only part of it is included."])
    paths = write_surface(tmp_path, np.full((9, 5), GAP))
    summary, printed, _ = run(tmp_path, capsys, *paths, "--solver", "network")
    assert summary["cases"][0]["solution"] == "incomplete"
    assert summary["all_complete"] is False
    row = next(line for line in printed.splitlines() if line.strip().startswith("501325"))
    assert "INCOMPLETE" in row and "62 %" in row
    assert "WARNING" in printed and "only part of it is included." in printed
    assert printed.index("WARNING") < printed.index("Inlet (Pa)")


def test_an_unconverged_case_shows_no_number_and_fails(tmp_path, capsys, monkeypatch):
    with_result(monkeypatch, converged=False, mass_flow_out_kg_s=1.2345e-3, turning_share=0.0,
                warnings=["The solution is NOT converged."])
    paths = write_surface(tmp_path, np.full((9, 5), GAP))
    summary, printed, _ = run(tmp_path, capsys, *paths, "--solver", "network", expected=1)
    assert summary["cases"][0]["solution"] == "not converged"
    assert "1.2345e-03" not in printed and "NOT CONVERGED" in printed


@pytest.mark.parametrize(
    ("arguments", "message"),
    [
        ([], "--deap"),
        (["x.csv", "y.csv"], "four"),
        (["--deap", "somewhere"], "--step"),
        (["--deap", "somewhere", "--step", "3"], "does not exist"),
        (["CSV", "--hole", "0.02", "0.05"], "--hole"),
        (["CSV", "--hole", "0.02", "0.05", "0.01", "open"], "--hole"),
        (["CSV", "--inlet-pressure", "-5"], "pressure"),
        (["CSV", "--direction", "+z"], "direction"),
        (["CSV", "--step", "3"], "--deap"),
    ],
)
def test_wrong_input_is_named(tmp_path, capsys, arguments, message):
    if "CSV" in arguments:
        arguments = [*write_surface(tmp_path, np.full((5, 5), GAP)), *arguments[1:]]
    assert message in run(tmp_path, capsys, *arguments, expected=2)


def test_earlier_results_are_set_aside(tmp_path, capsys):
    paths = write_surface(tmp_path, np.full((5, 5), GAP))
    run(tmp_path, capsys, *paths, "--inlet-pressure", f"{LOW + 1},{LOW + 2}")
    _, _, output = run(tmp_path, capsys, *paths)
    assert not (output / "leak_faces_0002.vtu").exists()
    assert len(list(output.glob("_previous_leak_runs/*/leak_faces_0002.vtu"))) == 1


def test_it_runs_without_tk_from_another_folder(tmp_path):
    paths = write_surface(tmp_path, np.full((5, 5), GAP))
    code = (
        "import sys\n"
        "for name in ('tkinter', '_tkinter'):\n"
        "    sys.modules[name] = None\n"
        f"sys.path.insert(0, {str(ROOT)!r})\n"
        "from dem_crack_mesher import cli\n"
        "raise SystemExit(cli.main(sys.argv[1:]))\n"
    )
    completed = subprocess.run(
        [sys.executable, "-c", code, "crack-leak", *paths],
        cwd=tmp_path, capture_output=True, text=True, timeout=120, check=False,
    )
    assert completed.returncode == 0, completed.stderr
    assert (tmp_path / "crack_leak_results" / "leak_summary.json").is_file()
