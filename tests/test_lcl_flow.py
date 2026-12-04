"""Local cubic law solver: analytic references, conservation, eta, files."""

import dataclasses
import json
import math
from configparser import ConfigParser
from pathlib import Path

import numpy as np
import pytest

from dem_crack_mesher.app import castem_pipeline_headless as headless
from dem_crack_mesher.flow import lcl_flow as lcl
from dem_crack_mesher.flow.lcl_flow import LCLSettings, solve_lcl

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "examples" / "input"
STEM = "ti60_crpa1_smfa5_numsp50_opmin1"
MU, RS, TEMPERATURE, P_OUT = 1.831e-5, 287.05, 298.15, 101325.0
LENGTH, WIDTH, GAP = 0.05, 0.11, 1.0e-4


def plates(nx=12, ny=21, gap=GAP, slope_y=0.0, slope_x=0.0):
    """Two parallel walls ``gap`` apart (vertically), optionally tilted."""

    x = np.linspace(0.0, WIDTH, nx)
    y = np.linspace(0.0, LENGTH, ny)
    mid = slope_y * y[:, None] + slope_x * x[None, :]
    return x, y, mid - gap / 2, mid + gap / 2


def rough(nx=31, ny=27, seed=7, contact=False):
    """A smooth random crack, optionally with a contact patch and an isolated pocket."""

    rng = np.random.default_rng(seed)
    x = np.linspace(-0.06, 0.06, nx)
    y = np.linspace(0.0, 0.09, ny)
    grid_x, grid_y = np.meshgrid(x, y)
    mid = 4.0e-3 * np.sin(40.0 * grid_x) * np.cos(31.0 * grid_y)
    gap = 1.2e-4 * (1.0 + 0.5 * np.sin(70.0 * grid_x + 1.0) * np.sin(55.0 * grid_y))
    gap += 1.0e-5 * rng.random(gap.shape)
    if contact:
        gap[8:13, 5:16] = 0.0
        gap[18:23, 20:25] = 0.0
        gap[20, 22] = 1.0e-4  # open pocket enclosed by contact: must carry no flow
    return x, y, mid - gap / 2, mid + gap / 2


def example_surface():
    from dem_crack_mesher.mesh.python_hole_interpolation import load_surface_csvs

    names = ("xrange", "yrange", "zfit_zmin", "zfit_zmax")
    return load_surface_csvs(*[INPUT / f"{name}_{STEM}.csv" for name in names])


def plate_mass_flow(pressure, gap=GAP):
    return WIDTH * gap**3 * (pressure**2 - P_OUT**2) / (24.0 * MU * RS * TEMPERATURE * LENGTH)


# ----------------------------------------------------------------- analytic references
def test_parallel_plates_match_the_compressible_cubic_law():
    result = solve_lcl(*plates(), LCLSettings(inlet_pressure="111325, 151325, 301325"))
    assert result.summary["conductance_m3"] == pytest.approx(
        WIDTH * GAP**3 / (12.0 * LENGTH), rel=1e-12
    )
    for case in result.cases:
        data = case.summary
        assert data["mass_flow_kg_s"] == pytest.approx(plate_mass_flow(case.inlet_pressure), rel=1e-12)
        assert data["hydraulic_opening_m"] == pytest.approx(GAP, rel=1e-12)
        assert data["flow_ratio_to_parallel_plates"] == pytest.approx(1.0, rel=1e-12)
        assert data["mass_balance_error"] < 1e-12
        assert data["bulk_reynolds"] == pytest.approx(
            2.0 * data["mass_flow_kg_s"] / (MU * WIDTH), rel=1e-12
        )


def test_plate_fields_follow_the_analytic_profiles():
    x, y, zmin, zmax = plates()
    case = solve_lcl(x, y, zmin, zmax, LCLSettings(inlet_pressure="151325")).cases[0]
    pressure = case.node_fields["pressure"]
    exact = np.sqrt(151325.0**2 + (P_OUT**2 - 151325.0**2) * y[:, None] / LENGTH)
    assert np.allclose(pressure, exact * np.ones_like(pressure), rtol=1e-12)
    assert np.allclose(case.node_fields["temperature"], TEMPERATURE)
    # velocity = mass flux / (density * gap), along +y only
    mass_flux = case.summary["mass_flow_kg_s"] / WIDTH
    cell_pressure = 0.25 * (pressure[:-1, :-1] + pressure[:-1, 1:] + pressure[1:, 1:] + pressure[1:, :-1])
    # the cell density is taken at the mean of P^2 over the cell corners
    density = np.sqrt(0.5 * (pressure[:-1, :-1] ** 2 + pressure[1:, :-1] ** 2)) / (RS * TEMPERATURE)
    assert np.allclose(case.cell_fields["velocity_y"], mass_flux / (density * GAP), rtol=1e-12)
    assert np.allclose(case.cell_fields["velocity_x"], 0.0, atol=1e-9)
    assert np.allclose(case.cell_fields["velocity_z"], 0.0, atol=1e-12)
    assert np.allclose(case.cell_fields["mass_flux"], mass_flux, rtol=1e-12)
    assert np.all(np.diff(cell_pressure[:, 0]) < 0.0)
    assert case.cell_fields["speed"][-1, 0] > case.cell_fields["speed"][0, 0]  # the gas expands


def test_incompressible_plates():
    settings = LCLSettings(
        fluid="incompressible", density=998.2, dynamic_viscosity=1.0e-3, inlet_pressure="102325"
    )
    case = solve_lcl(*plates(), settings).cases[0]
    exact = 998.2 * WIDTH * GAP**3 * 1000.0 / (12.0 * 1.0e-3 * LENGTH)
    assert case.summary["mass_flow_kg_s"] == pytest.approx(exact, rel=1e-12)
    assert case.summary["volume_flow_m3_s"] == pytest.approx(exact / 998.2, rel=1e-12)
    assert np.allclose(case.cell_fields["speed"], exact / (998.2 * WIDTH * GAP), rtol=1e-11)
    assert "mach" not in case.cell_fields


@pytest.mark.parametrize(
    ("plane", "aperture", "power"),
    [("inclined", "normal", 2.0), ("projected", "normal", 1.5), ("projected", "vertical", 0.0)],
)
def test_plane_tilted_along_the_flow(plane, aperture, power):
    """Walls ``GAP`` apart vertically on a plane of slope s: e_n = GAP / sqrt(1 + s^2).

    Inclined plane: the same gap over the longer path, G = b e_n^3 / (12 L sqrt(1+s^2)).
    """

    slope = 0.5
    result = solve_lcl(*plates(slope_y=slope), LCLSettings(plane=plane, aperture=aperture))
    exact = WIDTH * GAP**3 / (12.0 * LENGTH * (1.0 + slope**2) ** power)
    assert result.summary["conductance_m3"] == pytest.approx(exact, rel=1e-11)


def test_plane_tilted_across_the_flow_is_wider_on_the_inclined_plane():
    slope = 0.75
    result = solve_lcl(*plates(slope_x=slope), LCLSettings())
    # e_n = GAP / sqrt(1+s^2) and the true width is b sqrt(1+s^2)
    exact = WIDTH * GAP**3 / (12.0 * LENGTH * (1.0 + slope**2))
    assert result.summary["conductance_m3"] == pytest.approx(exact, rel=1e-11)
    case = result.cases[0]
    assert np.allclose(case.cell_fields["velocity_z"], 0.0, atol=1e-12)


def test_inclined_velocity_is_tangent_to_the_mid_surface():
    slope = 0.5
    x, y, zmin, zmax = plates(slope_y=slope)
    case = solve_lcl(x, y, zmin, zmax, LCLSettings()).cases[0]
    assert np.allclose(
        case.cell_fields["velocity_z"], slope * case.cell_fields["velocity_y"], rtol=1e-12
    )
    # mass flow = density * speed * e_n * width, with the speed along the incline
    density = case.cell_fields["density"]
    gap_normal = GAP / math.sqrt(1.0 + slope**2)
    flow = density * case.cell_fields["speed"] * gap_normal * WIDTH
    assert np.allclose(flow, case.summary["mass_flow_kg_s"], rtol=1e-11)


def test_series_and_parallel_openings():
    """Two openings in series (along the flow) and in parallel (across it)."""

    x = np.linspace(0.0, WIDTH, 13)
    y = np.linspace(0.0, LENGTH, 21)
    e1, e2 = 1.0e-4, 2.0e-4
    gap = np.where(y[:, None] <= LENGTH / 2, e1, e2) * np.ones((y.size, x.size))
    # node-based openings: the row of cells next to the step has a mean opening, so
    # compare with the exact piecewise solution of the discrete cell field instead
    series = solve_lcl(x, y, -gap / 2, gap / 2, LCLSettings(plane="projected", aperture="vertical"))
    cells = series.geometry.e_z[:, 0]
    exact = WIDTH / (12.0 * np.sum(np.diff(y) / cells**3))
    assert series.summary["conductance_m3"] == pytest.approx(exact, rel=1e-11)

    gap = np.where(x[None, :] <= WIDTH / 2, e1, e2) * np.ones((y.size, x.size))
    parallel = solve_lcl(x, y, -gap / 2, gap / 2, LCLSettings(plane="projected", aperture="vertical"))
    cells = parallel.geometry.e_z[0, :]
    exact = np.sum(np.diff(x) * cells**3) / (12.0 * LENGTH)
    assert parallel.summary["conductance_m3"] == pytest.approx(exact, rel=1e-11)


# ----------------------------------------------------------------- consistency
@pytest.mark.parametrize("contact", [False, True])
def test_mass_is_conserved_on_a_rough_crack(contact):
    x, y, zmin, zmax = rough(contact=contact)
    result = solve_lcl(x, y, zmin, zmax, LCLSettings(inlet_pressure="201325"))
    case = result.cases[0]
    assert result.summary["conductance_balance_error"] < 1e-10
    assert case.summary["mass_balance_error"] < 1e-10
    # the flow through every section equals the inlet flow
    flux = np.nan_to_num(case.cell_fields["mass_flux_y"])
    sections = (flux * np.diff(x)[None, :]).sum(axis=1)
    assert np.allclose(sections, case.summary["mass_flow_kg_s"], rtol=1e-9)
    pressure = case.node_fields["pressure"]
    assert np.nanmax(pressure) <= 201325.0 * (1 + 1e-12)
    assert np.nanmin(pressure) >= P_OUT * (1 - 1e-12)


def test_contact_and_isolated_pockets():
    x, y, zmin, zmax = rough(contact=True)
    result = solve_lcl(x, y, zmin, zmax, LCLSettings())
    grid = result.summary["grid"]
    assert grid["closed_cells"] > 0
    assert grid["percolating"]
    case = result.cases[0]
    closed = ~result.geometry.open_cells
    assert np.all(np.isnan(case.cell_fields["speed"][closed]))
    open_reference = solve_lcl(*rough(contact=False), LCLSettings())
    assert result.summary["conductance_m3"] < open_reference.summary["conductance_m3"]


def test_a_closed_band_stops_the_flow():
    x, y, zmin, zmax = plates()
    zmax = zmax.copy()
    zmax[10, :] = zmin[10, :]  # contact line across the whole width
    result = solve_lcl(x, y, zmin, zmax, LCLSettings())
    assert not result.summary["grid"]["percolating"]
    assert result.summary["conductance_m3"] == 0.0
    assert result.cases[0].summary["mass_flow_kg_s"] == 0.0
    assert any("No open path" in message for message in result.summary["warnings"])


def test_an_enclosed_pocket_is_reported_and_carries_no_flow():
    x, y, zmin, zmax = plates(nx=16, ny=21)
    zmax = zmax.copy()
    zmax[5:11, 4:10] = zmin[5:11, 4:10]
    zmax[7:9, 6:8] = zmin[7:9, 6:8] + GAP  # one open cell inside the contact patch
    result = solve_lcl(x, y, zmin, zmax, LCLSettings())
    assert result.summary["grid"]["isolated_cells"] == 1
    assert np.isnan(result.cases[0].cell_fields["speed"][7, 6])
    assert any("touch neither" in message for message in result.summary["warnings"])


def test_the_four_flow_directions_agree():
    x, y, zmin, zmax = rough()
    reference = solve_lcl(x, y, zmin, zmax, LCLSettings(flow_direction="+y"))
    reverse = solve_lcl(x, y, zmin, zmax, LCLSettings(flow_direction="-y"))
    # reciprocity of the linear problem
    assert reverse.summary["conductance_m3"] == pytest.approx(
        reference.summary["conductance_m3"], rel=1e-10
    )
    # the same crack described with x and y exchanged
    for direction in ("+x", "-x"):
        swapped = solve_lcl(y, x, zmin.T, zmax.T, LCLSettings(flow_direction=direction))
        assert swapped.summary["conductance_m3"] == pytest.approx(
            reference.summary["conductance_m3"], rel=1e-10
        )
        assert swapped.summary["geometry"]["length_m"] == pytest.approx(0.09)
    case = reverse.cases[0]
    assert np.nanmean(case.cell_fields["velocity_y"]) < 0.0
    assert np.allclose(case.node_fields["pressure"][-1, :], 111325.0)


def test_refinement_keeps_plates_exact_and_converges_on_a_rough_crack():
    coarse = solve_lcl(*plates(nx=4, ny=5), LCLSettings())
    fine = solve_lcl(*plates(nx=4, ny=5), LCLSettings(refinement=3))
    assert fine.geometry.shape == (12, 9)
    assert fine.summary["conductance_m3"] == pytest.approx(coarse.summary["conductance_m3"], rel=1e-12)

    x, y, zmin, zmax = rough()
    report = lcl.grid_convergence(x, y, zmin, zmax, LCLSettings(), levels=(1, 2, 4))
    changes = [abs(level["change_from_previous"]) for level in report["levels"][1:]]
    assert changes[1] < changes[0] < 0.05
    assert report["apparent_order"] == pytest.approx(2.0, abs=0.6)
    assert report["estimated_error_of_finest"] < changes[1]


def test_non_uniform_grids_are_supported():
    x = np.array([0.0, 0.01, 0.015, 0.04, 0.07, WIDTH])
    y = np.array([0.0, 0.002, 0.01, 0.03, 0.031, LENGTH])
    zmin = np.zeros((y.size, x.size))
    result = solve_lcl(x, y, zmin, zmin + GAP, LCLSettings())
    assert result.summary["conductance_m3"] == pytest.approx(WIDTH * GAP**3 / (12 * LENGTH), rel=1e-12)


def test_two_dimensional_coordinate_arrays_and_bad_grids():
    x, y, zmin, zmax = plates()
    grid_x, grid_y = np.meshgrid(x, y)
    result = solve_lcl(grid_x, grid_y, zmin, zmax)
    assert result.summary["conductance_m3"] == pytest.approx(WIDTH * GAP**3 / (12 * LENGTH), rel=1e-12)
    with pytest.raises(ValueError):
        solve_lcl(grid_x + 1e-3 * grid_y, grid_y, zmin, zmax)  # not rectilinear
    with pytest.raises(ValueError, match="monotonic"):
        solve_lcl(np.r_[x[:5], x[3], x[6:]], y, zmin, zmax)
    # axes given in decreasing order are reoriented, not rejected
    x, y, zmin, zmax = rough()
    reference = solve_lcl(x, y, zmin, zmax)
    flipped = solve_lcl(x[::-1], y[::-1], zmin[::-1, ::-1], zmax[::-1, ::-1])
    assert flipped.summary["conductance_m3"] == pytest.approx(
        reference.summary["conductance_m3"], rel=1e-12
    )
    assert np.all(np.diff(flipped.geometry.x) > 0) and np.all(np.diff(flipped.geometry.y) > 0)
    x, y, zmin, zmax = plates()
    with pytest.raises(ValueError):
        solve_lcl(x, y, zmin[:-1], zmax)  # shape mismatch


def test_interpenetrating_walls_are_clipped_and_reported():
    x, y, zmin, zmax = plates()
    zmax = zmax.copy()
    zmax[3, 4] = zmin[3, 4] - 1.0e-5
    result = solve_lcl(x, y, zmin, zmax, LCLSettings())
    assert result.geometry.clipped_nodes == 1
    assert result.geometry.e_z.min() >= 0.0
    assert any("below" in message or "clipped" in message for message in result.summary["warnings"])


# ----------------------------------------------------------------- eta
@pytest.mark.parametrize(
    ("eta", "factor"),
    [
        ("0.4", 0.4),
        ("min(1, (e/2e-4)**1.5)", 0.5**1.5),
        ("min(1, (e_um/200)**1.5)", 0.5**1.5),
        ("where(e_um > 50, 0.25, 1)", 0.25),
        ("0.5 if e > 1e-3 else 0.8", 0.8),
        ("clip(e/e_mean, 0, 0.7)", 0.7),
        ("0.2 + 0.1*(e_n == e_z) + 0*slope + 0*x + 0*y", 0.3),
    ],
)
def test_eta_scales_the_plate_conductance(eta, factor):
    result = solve_lcl(*plates(), LCLSettings(eta=eta))
    assert result.summary["conductance_m3"] == pytest.approx(
        factor * WIDTH * GAP**3 / (12.0 * LENGTH), rel=1e-12
    )
    assert result.summary["eta"]["min"] == pytest.approx(factor)


def test_eta_function_of_opening_changes_the_distribution_not_only_the_level():
    x, y, zmin, zmax = rough()
    base = solve_lcl(x, y, zmin, zmax, LCLSettings())
    reduced = solve_lcl(x, y, zmin, zmax, LCLSettings(eta="min(1, (e_um/150)**2)"))
    constant = solve_lcl(x, y, zmin, zmax, LCLSettings(eta="0.5"))
    assert reduced.summary["conductance_m3"] < base.summary["conductance_m3"]
    assert constant.summary["conductance_m3"] == pytest.approx(
        0.5 * base.summary["conductance_m3"], rel=1e-12
    )
    # a constant factor leaves the pressure field unchanged; a function of e does not
    p0 = base.cases[0].node_fields["pressure"]
    assert np.allclose(constant.cases[0].node_fields["pressure"], p0, rtol=1e-12)
    assert np.abs(reduced.cases[0].node_fields["pressure"] - p0).max() > 1.0


def test_anisotropic_eta():
    x, y, zmin, zmax = plates()
    along = solve_lcl(x, y, zmin, zmax, LCLSettings(eta_x="0.01", eta_y="0.3"))
    assert along.summary["conductance_m3"] == pytest.approx(
        0.3 * WIDTH * GAP**3 / (12.0 * LENGTH), rel=1e-12
    )
    assert along.summary["eta"]["anisotropic"]
    across = solve_lcl(y, x, zmin.T, zmax.T, LCLSettings(eta_x="0.01", eta_y="0.3", flow_direction="+x"))
    assert across.summary["conductance_m3"] == pytest.approx(
        0.01 * WIDTH * GAP**3 / (12.0 * LENGTH), rel=1e-12
    )
    # the tensor stays symmetric positive definite on an inclined rough crack
    x, y, zmin, zmax = rough()
    rough_result = solve_lcl(x, y, zmin, zmax, LCLSettings(eta_x="0.05", eta_y="0.9"))
    k = rough_result.permeability
    assert np.all(k.k11 * k.k22 - k.k12**2 > 0.0)
    assert rough_result.summary["conductance_balance_error"] < 1e-10


def test_eta_table(tmp_path):
    table = tmp_path / "eta.csv"
    table.write_text("# opening, eta\nopening_m; eta\n0; 0.1\n1e-4; 0.5\n2e-4; 0.9\n", encoding="utf-8")
    result = solve_lcl(
        *plates(), LCLSettings(eta="table(e)", eta_table="eta.csv"), base_directory=tmp_path
    )
    assert result.summary["conductance_m3"] == pytest.approx(
        0.5 * WIDTH * GAP**3 / (12.0 * LENGTH), rel=1e-12
    )
    loaded = lcl.EtaTable.from_file(table)
    assert loaded(np.array([5e-5, 1.5e-4, 1.0])) == pytest.approx([0.3, 0.7, 0.9])
    with pytest.raises(FileNotFoundError):
        solve_lcl(*plates(), LCLSettings(eta="table(e)", eta_table="missing.csv"), base_directory=tmp_path)
    with pytest.raises(ValueError, match="eta_table is empty"):
        solve_lcl(*plates(), LCLSettings(eta="table(e)"))
    with pytest.raises(ValueError):
        lcl.EtaTable([0.0, 0.0], [0.1, 0.2])


@pytest.mark.parametrize(
    "expression",
    [
        "__import__('os').system('true')",
        "e.__class__",
        "(lambda: 1)()",
        "open('x')",
        "[1, 2][0]",
        "'text'",
        "e ^ 2",
        "unknown_name + 1",
        "sqrt(e, e)",
        "min(e)",
        "e if",
        "abs(e=1)",
        "",
        "(" * 400 + "e" + ")" * 400,
    ],
)
def test_eta_rejects_anything_but_arithmetic(expression):
    with pytest.raises(ValueError):
        LCLSettings(eta=expression).validated()


def test_eta_must_be_finite_and_non_negative():
    with pytest.raises(ValueError, match="negative|finite"):
        solve_lcl(*plates(), LCLSettings(eta="-0.5"))
    with pytest.raises(ValueError, match="negative|finite"):
        solve_lcl(*plates(), LCLSettings(eta="log(e - 1)"))
    enhanced = solve_lcl(*plates(), LCLSettings(eta="2"))
    assert any("exceeds 1" in message for message in enhanced.summary["warnings"])


# ----------------------------------------------------------------- thermal extension
def test_isothermal_when_the_inlet_temperature_equals_the_wall_temperature():
    reference = solve_lcl(*plates(), LCLSettings())
    same = solve_lcl(*plates(), LCLSettings(inlet_temperature=TEMPERATURE))
    assert not same.settings.thermal
    assert same.cases[0].summary["mass_flow_kg_s"] == reference.cases[0].summary["mass_flow_kg_s"]


def test_thermal_entry_decay_and_energy_balance():
    length, width, gap = 0.05, 0.02, 3.0e-4
    settings = LCLSettings(inlet_pressure="103325", inlet_temperature=400.0, temperature=300.0)
    errors = []
    for cells in (80, 320):
        x = np.linspace(0.0, width, 4)
        y = np.linspace(0.0, length, cells + 1)
        zmin = np.zeros((y.size, x.size))
        case = solve_lcl(x, y, zmin, zmin + gap, settings).cases[0]
        data = case.summary
        entry = 1004.4 * data["mass_flow_per_width_kg_m_s"] * gap / (7.5407 * 0.0261)
        assert data["thermal_entry_length_m"] == pytest.approx(entry, rel=1e-9)
        exact = 300.0 + 100.0 * np.exp(-y / entry)
        errors.append(np.abs(case.node_fields["temperature"][:, 1] - exact).max())
        assert data["energy_balance_error"] < 1e-8
        assert data["mass_balance_error"] < 1e-8
        assert 300.0 <= data["outlet_mixing_temperature_K"] < 301.0
        temperature = case.node_fields["temperature"]
        assert temperature.min() >= 300.0 - 1e-9 and temperature.max() <= 400.0 + 1e-9
    assert errors[1] < 0.3 * errors[0]  # first-order upwind: error / 4 when cells x 4
    # the coupled flow lies between the two isothermal limits
    x = np.linspace(0.0, width, 4)
    y = np.linspace(0.0, length, 81)
    zmin = np.zeros((y.size, x.size))
    cold = solve_lcl(x, y, zmin, zmin + gap, LCLSettings(inlet_pressure="103325", temperature=300.0))
    hot = solve_lcl(x, y, zmin, zmin + gap, LCLSettings(inlet_pressure="103325", temperature=400.0))
    coupled = solve_lcl(x, y, zmin, zmin + gap, settings)
    flows = [r.cases[0].summary["mass_flow_kg_s"] for r in (hot, coupled, cold)]
    assert flows[0] < flows[1] < flows[2]


def test_sutherland_viscosity():
    settings = LCLSettings(viscosity_model="sutherland")
    assert settings.viscosity(298.15) == pytest.approx(1.831e-5)
    assert settings.viscosity(400.0) == pytest.approx(
        1.831e-5 * (400.0 / 298.15) ** 1.5 * (298.15 + 110.4) / (400.0 + 110.4)
    )
    x, y, zmin, zmax = rough()
    thermal = LCLSettings(
        inlet_pressure="201325", inlet_temperature=413.15, temperature=293.15,
        viscosity_model="sutherland",
    )
    case = solve_lcl(x, y, zmin, zmax, thermal).cases[0]
    assert case.summary["energy_balance_error"] < 1e-8
    assert case.summary["thermal_iterations"] < 30


# ----------------------------------------------------------------- settings
def test_pressure_lists():
    assert lcl.parse_pressure_list("111325") == (111325.0,)
    assert lcl.parse_pressure_list("1e5, 2e5 ; 3e5") == (1e5, 2e5, 3e5)
    assert lcl.parse_pressure_list("111325:201325:30000") == (111325.0, 141325.0, 171325.0, 201325.0)
    assert lcl.parse_pressure_list("1e5:2e5:6e4") == (1e5, 1.6e5)
    for bad in ("", "abc", "1e5:2e5", "2e5:1e5:1e4", "1e5:2e5:0", "1e5:2e5:-1", "-5", "nan"):
        with pytest.raises(ValueError):
            lcl.parse_pressure_list(bad)


def test_settings_validation():
    for bad in (
        {"plane": "tilted"},
        {"aperture": "mean"},
        {"fluid": "water"},
        {"flow_direction": "y"},
        {"backend": "fortran"},
        {"inlet_pressure": "90000"},
        {"outlet_pressure": -1.0},
        {"temperature": 0.0},
        {"refinement": 0},
        {"refinement": 2.0},
        {"dynamic_viscosity": 0.0},
        {"contact_threshold": -1e-6},
        {"heat_capacity": 200.0},
        {"output_directory": " "},
        {"castem_version": "latest"},
        {"viscosity_model": "power"},
    ):
        with pytest.raises(ValueError):
            LCLSettings(**bad).validated()


def test_settings_round_trip_through_an_ini_section(tmp_path):
    settings = LCLSettings(
        plane="projected",
        aperture="vertical",
        eta="min(1, (e_um/150)**1.2) % 2",
        eta_x="0.5",
        inlet_pressure="111325:201325:30000",
        inlet_temperature=350.0,
        density=None,
        refinement=3,
        write_csv=False,
        backend="castem",
        castem_version="26",
    ).validated()
    parser = ConfigParser(interpolation=None)
    parser["lcl"] = lcl.settings_to_mapping(settings)
    path = tmp_path / "lcl.ini"
    with path.open("w", encoding="utf-8") as stream:
        parser.write(stream)
    back = ConfigParser(interpolation=None, inline_comment_prefixes=("#", ";"))
    back.read(path, encoding="utf-8")
    assert lcl.settings_from_mapping(dict(back["lcl"])) == settings
    assert lcl.settings_from_mapping({}) == LCLSettings()
    assert lcl.settings_from_mapping({"enabled": "true", "ETA": " 0.5 "}).eta == "0.5"
    with pytest.raises(ValueError, match="Unknown"):
        lcl.settings_from_mapping({"permeability": "1"})
    with pytest.raises(ValueError, match="not a number"):
        lcl.settings_from_mapping({"temperature": "warm"})
    with pytest.raises(ValueError, match="not an integer"):
        lcl.settings_from_mapping({"refinement": "2.5"})
    with pytest.raises(ValueError, match="true or false"):
        lcl.settings_from_mapping({"write_csv": "maybe"})
    assert lcl.settings_from_mapping({"inlet_temperature": "wall"}).inlet_temperature is None


def test_documented_ini_lists_every_option_with_its_default():
    parser = ConfigParser(interpolation=None, inline_comment_prefixes=("#", ";"))
    parser.read(ROOT / "examples" / "scientific-run.ini", encoding="utf-8-sig")
    section = dict(parser["lcl"])
    assert section.pop("enabled") == "false"
    assert set(section) == {field.name for field in dataclasses.fields(LCLSettings)}
    assert lcl.settings_from_mapping(section) == LCLSettings()


# ----------------------------------------------------------------- files
def test_results_round_trip(tmp_path):
    x, y, zmin, zmax = rough(contact=True)
    settings = LCLSettings(
        inlet_pressure="111325, 201325", eta="min(1, (e_um/150)**1.2)", figure_dpi=60
    )
    surface = type("Surface", (), {"x": x, "y": y, "zmin": zmin, "zmax": zmax})()
    result = lcl.run_lcl(surface, settings, tmp_path)
    folder = tmp_path / "lcl_results"
    for name in (lcl.RESULT_FILE, lcl.SUMMARY_FILE, lcl.FLOW_CURVE_FILE, "lcl_field_pressure.csv",
                 "lcl_field_temperature.csv", "lcl_field_speed.csv", "lcl_overview.png",
                 "lcl_pressure.png", "lcl_temperature.png", "lcl_velocity.png"):
        assert (folder / name).is_file(), name
    summary = json.loads((folder / lcl.SUMMARY_FILE).read_text(encoding="utf-8"))
    assert summary["cases"][1]["mass_flow_kg_s"] == result.cases[1].summary["mass_flow_kg_s"]
    assert summary["settings"]["eta"] == settings.eta
    curve = np.genfromtxt(folder / lcl.FLOW_CURVE_FILE, delimiter=",", names=True)
    assert curve.shape == (2,)
    assert curve["mass_flow_kg_s"][1] == pytest.approx(result.cases[1].summary["mass_flow_kg_s"])
    pressure = np.loadtxt(folder / "lcl_field_pressure.csv", delimiter=",")
    assert np.allclose(pressure, result.cases[1].node_fields["pressure"], equal_nan=True)

    loaded = lcl.load_results(folder)
    assert loaded.settings == result.settings
    assert len(loaded.cases) == 2
    for mine, theirs in zip(result.cases, loaded.cases):
        for key, values in mine.node_fields.items():
            assert np.array_equal(values, theirs.node_fields[key], equal_nan=True)
        for key, values in mine.cell_fields.items():
            assert np.array_equal(values, theirs.cell_fields[key], equal_nan=True)
    assert np.array_equal(loaded.geometry.open_cells, result.geometry.open_cells)
    assert np.array_equal(loaded.permeability.k12, result.permeability.k12)
    assert loaded.summary["conductance_m3"] == result.summary["conductance_m3"]

    # a second run archives the first one instead of mixing files
    lcl.run_lcl(surface, dataclasses.replace(settings, write_csv=False, write_figures=False), tmp_path)
    archived = list((folder / "_previous_lcl_runs").iterdir())
    assert len(archived) == 1 and (archived[0] / lcl.RESULT_FILE).is_file()
    assert not (folder / "lcl_field_pressure.csv").exists()
    with pytest.raises(FileExistsError):
        lcl.run_lcl(surface, dataclasses.replace(settings, archive_existing=False), tmp_path)
    with pytest.raises((ValueError, OSError)):
        (tmp_path / "other.h5").write_bytes(b"not hdf5")
        lcl.load_results(tmp_path / "other.h5")


def test_summary_json_is_strict_when_a_value_is_not_finite(tmp_path):
    x, y, zmin, zmax = plates()
    surface = type("Surface", (), {"x": x, "y": y, "zmin": zmin, "zmax": zmax})()
    settings = LCLSettings(write_csv=False, write_figures=False)
    result = lcl.run_lcl(surface, settings, tmp_path / "first")
    result.summary["thermal_entry_length_m"] = math.inf
    result.summary["hydraulic_opening_m"] = np.float64("nan")
    result.summary["listed"] = [np.float64("-inf"), 1.5]
    folder = tmp_path / "strict"
    folder.mkdir()
    lcl.write_results(result, folder)

    text = (folder / lcl.SUMMARY_FILE).read_text(encoding="utf-8")
    assert "NaN" not in text and "Infinity" not in text

    def refuse(constant):
        raise AssertionError(f"non-standard JSON constant {constant}")

    summary = json.loads(text, parse_constant=refuse)
    assert summary["thermal_entry_length_m"] is None
    assert summary["hydraulic_opening_m"] is None
    assert summary["listed"] == [None, 1.5]
    assert math.isinf(result.summary["thermal_entry_length_m"])  # in-memory value untouched


def test_bundled_surface_is_solved_consistently():
    x, y, zmin, zmax = example_surface()
    inclined = solve_lcl(x, y, zmin, zmax, LCLSettings())
    projected = solve_lcl(x, y, zmin, zmax, LCLSettings(plane="projected"))
    vertical = solve_lcl(x, y, zmin, zmax, LCLSettings(plane="projected", aperture="vertical"))
    g = [r.summary["conductance_m3"] for r in (inclined, projected, vertical)]
    assert 0.0 < g[0] < g[1] < g[2]  # each simplification overestimates the flow
    assert inclined.summary["grid"]["open_cells"] == 49 * 49
    assert inclined.summary["geometry"]["length_m"] == pytest.approx(0.9)
    assert inclined.summary["geometry"]["width_m"] == pytest.approx(1.2)
    assert inclined.summary["conductance_balance_error"] < 1e-10


def test_command_line(tmp_path, capsys):
    names = ("xrange", "yrange", "zfit_zmin", "zfit_zmax")
    files = [str(INPUT / f"{name}_{STEM}.csv") for name in names]
    code = lcl.main(
        [*files, "--workdir", str(tmp_path), "--set", "eta=0.5", "--set", "write_figures=false",
         "--set", "write_csv=false"]
    )
    assert code == 0
    assert (tmp_path / "lcl_results" / lcl.RESULT_FILE).is_file()
    assert "mass flow" in capsys.readouterr().out
    assert lcl.main([*files, "--workdir", str(tmp_path), "--set", "plane=wrong"]) != 0


def test_headless_lcl_example(tmp_path, capsys):
    source = ROOT / "examples" / "lcl" / "run.ini"
    text = source.read_text(encoding="utf-8")
    text = text.replace("../../_runtime/lcl-example", str(tmp_path / "run").replace("\\", "/"))
    text = text.replace("../input/", str(INPUT).replace("\\", "/") + "/")
    text = text.replace("refinement = 2", "refinement = 1\nfigure_dpi = 60")
    config = tmp_path / "run.ini"
    config.write_text(text, encoding="utf-8")

    assert headless.main(["--validate-only", str(config)]) == 0
    assert '"lcl_configuration"' in capsys.readouterr().out
    assert headless.main([str(config)]) == 0
    report = json.loads((tmp_path / "run" / "headless-run-report.json").read_text(encoding="utf-8"))
    assert report["lcl"]["success"] is True
    assert report["lcl"]["backend"]["name"] == "python"
    assert len(report["lcl"]["cases"]) == 4
    assert "mesh" not in report and "fiss" not in report
    folder = tmp_path / "run" / "lcl_results"
    assert (folder / lcl.RESULT_FILE).is_file() and (folder / "lcl_overview.png").is_file()

    # the stage is off unless requested, and its errors fail the run without a traceback
    setup = headless.load_setup(ROOT / "examples" / "scientific-run.ini")
    assert setup.lcl is None
    broken = tmp_path / "broken.ini"
    broken.write_text(text.replace("eta = min(1, (e_um/100)**1.0)", "eta = -1"), encoding="utf-8")
    assert headless.main([str(broken)]) == 1
    capsys.readouterr()
    unknown = tmp_path / "unknown.ini"
    unknown.write_text(text.replace("backend = python", "solver = python"), encoding="utf-8")
    assert headless.main([str(unknown)]) == 2
    assert "Unknown [lcl] option" in capsys.readouterr().err


# ----------------------------------------------------------------- edge cases found in review
def test_point_connections_between_cells_are_reported():
    e = 1.0e-4
    gap = e * np.array([[1.0, 1.0, 0.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0]])
    axis = np.arange(3.0)
    result = solve_lcl(axis, axis, 0 * gap, gap, LCLSettings(plane="projected", aperture="vertical"))
    grid = result.summary["grid"]
    assert grid["open_cells"] == 2 and grid["corner_junctions"] == 1
    assert grid["percolating"] and not grid["edge_percolating"]
    assert any("point connections" in message for message in result.summary["warnings"])
    # refinement resolves the pass between the two contact points
    fine = solve_lcl(
        axis, axis, 0 * gap, gap, LCLSettings(plane="projected", aperture="vertical", refinement=8)
    )
    assert fine.summary["grid"]["edge_percolating"]
    assert not any("point connections" in message for message in fine.summary["warnings"])
    clean = solve_lcl(*rough(contact=True), LCLSettings())
    assert clean.summary["grid"]["edge_percolating"]


def test_undershoot_near_a_vacuum_outlet_is_an_error_not_a_clipped_pressure():
    axis = np.linspace(0.0, 1.0, 4)
    grid_x, grid_y = np.meshgrid(axis, axis)
    zmin = 10.0 * (grid_x + grid_y)
    settings = LCLSettings(flow_direction="+x", inlet_pressure="200000", outlet_pressure=1000.0)
    with pytest.raises(ValueError, match="undershoots"):
        solve_lcl(axis, axis, zmin, zmin + 1.0e-4, settings)
    # at ordinary pressures the same crack is solved, and the overshoot is reported
    result = solve_lcl(axis, axis, zmin, zmin + 1.0e-4, LCLSettings(flow_direction="+x"))
    overshoot = result.cases[0].summary["potential_overshoot"]
    assert 1.0e-3 < overshoot < 1.0
    assert any("leaves the range" in message for message in result.summary["warnings"])
    assert solve_lcl(*plates(), LCLSettings()).cases[0].summary["potential_overshoot"] < 1e-12


def test_energy_balance_holds_with_backflow_at_boundary_nodes():
    axis = np.linspace(0.0, 1.0, 4)
    grid_x, grid_y = np.meshgrid(axis, axis)
    zmin = 10.0 * (grid_x + grid_y)
    settings = LCLSettings(flow_direction="+x", inlet_temperature=400.0)
    case = solve_lcl(axis, axis, zmin, zmin + 1.0e-4, settings).cases[0]
    assert case.summary["energy_balance_error"] < 1e-9
    temperature = case.node_fields["temperature"]
    assert temperature.min() >= 298.15 - 1e-9 and temperature.max() <= 400.0 + 1e-9


def test_thermal_entry_length_uses_the_true_surface_width():
    # crack tilted across the flow: twice the wall area per unit projected width
    x = np.linspace(0.0, 0.05, 161)
    y = np.linspace(0.0, 0.02, 5)
    mid = math.sqrt(3.0) * y[:, None] * np.ones((y.size, x.size))
    gap_normal = 3.0e-4
    gap = gap_normal * 2.0  # vertical gap of a 60 degree incline
    settings = LCLSettings(
        flow_direction="+x", inlet_pressure="103325", inlet_temperature=400.0, temperature=300.0
    )
    case = solve_lcl(x, y, mid - gap / 2, mid + gap / 2, settings).cases[0]
    flow = case.summary["mass_flow_kg_s"]
    exact = flow * 1004.4 * gap_normal / (2.0 * 0.02 * 7.5407 * 0.0261)
    assert case.summary["thermal_entry_length_m"] == pytest.approx(exact, rel=1e-9)
    profile = case.node_fields["temperature"][2, :]
    assert np.abs(profile - (300.0 + 100.0 * np.exp(-x / exact))).max() < 3.0


def test_thermal_model_is_for_gases_only():
    with pytest.raises(ValueError, match="ideal_gas only"):
        LCLSettings(fluid="incompressible", density=998.0, inlet_temperature=350.0).validated()
    LCLSettings(fluid="incompressible", density=998.0, inlet_temperature=298.15).validated()


def test_numpy_numbers_and_booleans_in_settings(tmp_path):
    settings = LCLSettings(
        temperature=np.float64(298.15), refinement=np.int64(2), outlet_pressure=101325
    ).validated()
    assert type(settings.temperature) is float and type(settings.refinement) is int
    assert type(settings.outlet_pressure) is float
    assert lcl.settings_from_mapping(lcl.settings_to_mapping(settings)) == settings
    surface = type("Surface", (), dict(zip(("x", "y", "zmin", "zmax"), plates())))()
    raw = LCLSettings(temperature=np.float64(298.15), write_csv=False, write_figures=False)
    lcl.run_lcl(surface, raw, tmp_path)
    assert lcl.load_results(tmp_path / "lcl_results").settings.temperature == 298.15
    for bad in ({"thermal_max_iterations": True}, {"refinement": True}, {"figure_dpi": False}):
        with pytest.raises(ValueError):
            LCLSettings(**bad).validated()


def test_zero_eta_closes_cells_and_one_sided_zero_is_rejected():
    x, y, zmin, zmax = rough()
    cut = solve_lcl(x, y, zmin, zmax, LCLSettings(eta="where(e_um < 100, 0, 1)"))
    grid = cut.summary["grid"]
    assert grid["eta_blocked_cells"] > 0
    assert grid["open_cells"] + grid["closed_cells"] == (x.size - 1) * (y.size - 1)
    assert grid["closed_cells"] == grid["eta_blocked_cells"]
    assert cut.summary["conductance_balance_error"] < 1e-10
    assert any("eta is zero" in message for message in cut.summary["warnings"])
    # the same cells closed by the tensor only: a tiny factor gives the same flow
    tiny = solve_lcl(x, y, zmin, zmax, LCLSettings(eta="where(e_um < 100, 1e-12, 1)"))
    assert cut.summary["conductance_m3"] == pytest.approx(tiny.summary["conductance_m3"], rel=1e-6)
    everywhere = solve_lcl(*plates(), LCLSettings(eta="0"))
    assert everywhere.summary["conductance_m3"] == 0.0
    assert not everywhere.summary["grid"]["percolating"]
    with pytest.raises(ValueError, match="vanish together"):
        solve_lcl(*plates(), LCLSettings(eta_x="0", eta_y="1", flow_direction="+x"))


def test_tiny_anisotropic_factors_keep_the_cross_term():
    axis = np.linspace(0.0, 3.0, 4)
    grid_x, grid_y = np.meshgrid(axis, axis)
    zmin = grid_x + grid_y
    reference = solve_lcl(axis, axis, zmin, zmin + 1.0e-4, LCLSettings())
    scaled = solve_lcl(
        axis, axis, zmin, zmin + 1.0e-4, LCLSettings(eta_x="1e-200", eta_y="1e-200")
    )
    assert scaled.summary["conductance_m3"] == pytest.approx(
        1e-200 * reference.summary["conductance_m3"], rel=1e-9
    )


def test_degenerate_inputs_give_controlled_errors():
    for text in ("100000:120000:1e-320", "1e400", "1e5:inf:1"):
        with pytest.raises(ValueError):
            lcl.parse_pressure_list(text)
    for expression in ("9" * 400, "1e999", "e * " + "9" * 400):
        with pytest.raises(ValueError):
            LCLSettings(eta=expression).validated()
    x, y, zmin, _ = plates()
    report = lcl.grid_convergence(x, y, zmin, zmin, LCLSettings(), levels=(1, 2, 4))
    assert [level["conductance_m3"] for level in report["levels"]] == [0.0, 0.0, 0.0]
    assert report["apparent_order"] is None


def test_a_locked_earlier_result_is_reported_readably(tmp_path, monkeypatch):
    """Windows refuses to move a file that a viewer or a spreadsheet holds open."""

    x, y, zmin, zmax = rough()
    surface = type("Surface", (), {"x": x, "y": y, "zmin": zmin, "zmax": zmax})()
    settings = LCLSettings(write_figures=False, write_csv=False)
    lcl.run_lcl(surface, settings, tmp_path)
    folder = tmp_path / "lcl_results"
    before = (folder / "lcl_results.h5").read_bytes()

    def locked(source, destination):
        raise PermissionError(13, "The process cannot access the file", source)

    monkeypatch.setattr(lcl.shutil, "move", locked)
    with pytest.raises(OSError, match="could not be set aside .*Close it if it is open"):
        lcl.run_lcl(surface, settings, tmp_path)
    monkeypatch.undo()
    assert (folder / "lcl_results.h5").read_bytes() == before  # nothing was lost
    result = lcl.run_lcl(surface, settings, tmp_path)
    assert result.cases and (folder / "lcl_results.h5").is_file()
    assert len(list((folder / "_previous_lcl_runs").glob("*/lcl_results.h5"))) == 1


def test_the_eta_table_travels_with_the_result(tmp_path):
    """The table is stored in the result file, so it can be drawn without the original file."""

    (tmp_path / "eta.csv").write_text("opening, eta\n0, 0.2\n5e-5, 0.6\n3e-4, 1\n", encoding="utf-8")
    x, y, zmin, zmax = rough()
    surface = type("Surface", (), {"x": x, "y": y, "zmin": zmin, "zmax": zmax})()
    settings = LCLSettings(
        eta="table(e)", eta_table="eta.csv", write_figures=False, write_csv=False
    )
    result = lcl.run_lcl(surface, settings, tmp_path, base_directory=tmp_path)
    assert np.array_equal(result.eta_table.opening, [0.0, 5.0e-5, 3.0e-4])
    (tmp_path / "eta.csv").unlink()
    loaded = lcl.load_results(tmp_path / "lcl_results")
    assert np.array_equal(loaded.eta_table.opening, result.eta_table.opening)
    assert np.array_equal(loaded.eta_table.eta, [0.2, 0.6, 1.0])
    assert loaded.eta_table.source.endswith("eta.csv")
    assert loaded.settings.eta_table == "eta.csv"
    plain = lcl.run_lcl(surface, LCLSettings(write_figures=False, write_csv=False), tmp_path / "b")
    assert plain.eta_table is None and lcl.load_results(tmp_path / "b" / "lcl_results").eta_table is None
