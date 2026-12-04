"""LCL figures and digests, drawn without a display."""

import matplotlib

matplotlib.use("Agg")

import numpy as np
import pytest
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from test_lcl_flow import GAP, P_OUT, plates, rough

from dem_crack_mesher.flow import lcl_postprocess as post
from dem_crack_mesher.flow.lcl_flow import LCLSettings, solve_lcl


def figure():
    fig = Figure(figsize=(6.0, 4.5))
    FigureCanvasAgg(fig)
    return fig


def rendered(fig) -> np.ndarray:
    fig.canvas.draw()
    return np.asarray(fig.canvas.buffer_rgba())


@pytest.fixture(scope="module")
def result():
    x, y, zmin, zmax = rough(contact=True)
    settings = LCLSettings(
        inlet_pressure="111325, 201325", eta="min(1, (e_um/150)**1.2)", eta_y="0.5"
    )
    return solve_lcl(x, y, zmin, zmax, settings)


def test_every_field_draws_as_a_map_and_on_the_mid_surface(result):
    keys = post.available_fields(result)
    assert {"pressure", "temperature", "speed", "velocity_x", "velocity_z", "mach", "e_n",
            "eta_x", "K12", "k11"} <= set(keys)
    for key in keys:
        values, location = post.field_values(result, key, 1)
        ny, nx = result.geometry.shape
        assert values.shape == ((ny + 1, nx + 1) if location == "node" else (ny, nx))
        fig = figure()
        post.draw_field(fig, result, key, 1)
        assert rendered(fig).std() > 0.0
        assert post.FIELDS[key].label in fig.axes[0].get_title(loc="left")
    for key in ("pressure", "speed", "K12"):
        fig = figure()
        post.draw_field(fig, result, key, 0, view="surface", cmap="magma")
        assert rendered(fig).std() > 0.0
    fig = figure()
    post.draw_field(fig, result, "speed", 0, log_scale=True, streamlines=False)
    assert rendered(fig).std() > 0.0
    with pytest.raises(ValueError):
        post.draw_field(figure(), result, "pressure", 0, view="contour")
    with pytest.raises(KeyError):
        post.field_values(result, "vorticity", 0)


def test_profiles_flow_curve_overview_and_eta(result):
    data = post.section_profiles(result, 1)
    flow = result.cases[1].summary["mass_flow_kg_s"]
    assert np.allclose(data["section_mass_flow"], flow, rtol=1e-9)
    assert data["pressure"][0] == pytest.approx(201325.0)
    assert data["pressure"][-1] == pytest.approx(P_OUT)
    assert data["node_distance"][0] == 0.0 and np.all(np.diff(data["node_distance"]) > 0.0)
    for draw in (
        lambda fig: post.draw_profiles(fig, result, 1),
        lambda fig: post.draw_flow_curve(fig, result, 0),
        lambda fig: post.draw_overview(fig, result, 1),
        lambda fig: post.draw_eta(
            fig, result.settings, openings=result.permeability.opening[result.geometry.open_cells]
        ),
        lambda fig: post.draw_eta(fig, LCLSettings(eta="0.5")),
    ):
        fig = figure()
        draw(fig)
        assert rendered(fig).std() > 0.0


def test_profiles_start_at_the_inlet_for_every_flow_direction():
    x, y, zmin, zmax = rough()
    for direction in ("+y", "-y", "+x", "-x"):
        solved = solve_lcl(x, y, zmin, zmax, LCLSettings(flow_direction=direction))
        data = post.section_profiles(solved, 0)
        assert data["pressure"][0] == pytest.approx(111325.0)
        assert data["pressure"][-1] == pytest.approx(P_OUT)
        assert np.all(np.diff(data["pressure"]) < 0.0)
        assert np.allclose(
            data["section_mass_flow"], solved.cases[0].summary["mass_flow_kg_s"], rtol=1e-9
        )
        fig = figure()
        post.draw_field(fig, solved, "pressure", 0)
        assert rendered(fig).std() > 0.0


def test_probe_reads_the_field_under_the_pointer(result):
    geometry = result.geometry
    row, column = 3, 4
    x = 0.5 * (geometry.x[column] + geometry.x[column + 1])
    y = 0.5 * (geometry.y[row] + geometry.y[row + 1])
    value, unit = post.probe(result, "speed", 1, x, y)
    assert unit == "m/s"
    assert value == pytest.approx(result.cases[1].cell_fields["speed"][row, column])
    value, unit = post.probe(result, "e_n", 0, x, y)
    assert unit == "um" and value == pytest.approx(geometry.e_n[row, column] * 1e6)
    value, unit = post.probe(result, "pressure", 1, geometry.x[column], geometry.y[row])
    assert value == pytest.approx(result.cases[1].node_fields["pressure"][row, column])
    pressure = result.cases[1].node_fields["pressure"]
    value, _ = post.probe(result, "pressure", 1, x, y)
    corners = pressure[row : row + 2, column : column + 2]
    assert value == pytest.approx(corners.mean())
    closed = np.argwhere(~geometry.open_cells)[0]
    x_closed = 0.5 * (geometry.x[closed[1]] + geometry.x[closed[1] + 1])
    y_closed = 0.5 * (geometry.y[closed[0]] + geometry.y[closed[0] + 1])
    assert post.probe(result, "speed", 0, x_closed, y_closed) is None
    assert post.probe(result, "speed", 0, geometry.x[-1] + 1.0, y) is None
    assert post.probe(result, "pressure", 0, geometry.x[-1], geometry.y[-1]) is not None


def test_summary_text(result):
    text = post.format_summary(result)
    for token in ("plane            inclined", "eta_y            0.5", "conductance", "LOAD  P_in = 111325",
                  "LOAD  P_in = 201325", "mass balance", "built-in (Python)"):
        assert token in text
    one = post.format_summary(result, 1)
    assert "LOAD  P_in = 201325" in one and "LOAD  P_in = 111325" not in one


def test_special_results_still_draw(tmp_path):
    # isothermal incompressible, non-uniform grid
    x = np.array([0.0, 0.01, 0.015, 0.04, 0.07, 0.11])
    y = np.array([0.0, 0.002, 0.01, 0.03, 0.031, 0.05])
    zmin = np.zeros((y.size, x.size))
    liquid = solve_lcl(
        x, y, zmin, zmin + GAP,
        LCLSettings(fluid="incompressible", density=998.2, dynamic_viscosity=1e-3, inlet_pressure="102325"),
    )
    assert "mach" not in post.available_fields(liquid)
    # no connected path
    x, y, zmin, zmax = plates()
    zmax = zmax.copy()
    zmax[10, :] = zmin[10, :]
    blocked = solve_lcl(x, y, zmin, zmax, LCLSettings())
    # thermal entry
    x, y, zmin, zmax = rough()
    thermal = solve_lcl(
        x, y, zmin, zmax, LCLSettings(inlet_pressure="201325", inlet_temperature=400.0, refinement=2)
    )
    assert "entry length" in post.format_summary(thermal)
    for solved in (liquid, blocked, thermal):
        for draw in (
            lambda fig, r=solved: post.draw_field(fig, r, "speed", 0),
            lambda fig, r=solved: post.draw_field(fig, r, "temperature", 0, view="surface"),
            lambda fig, r=solved: post.draw_profiles(fig, r, 0),
            lambda fig, r=solved: post.draw_flow_curve(fig, r),
            lambda fig, r=solved: post.draw_overview(fig, r, 0),
        ):
            fig = figure()
            draw(fig)
            assert rendered(fig).std() > 0.0
        assert post.format_summary(solved)
    written = post.save_standard_figures(thermal, tmp_path, dpi=50)
    assert {"overview", "pressure", "temperature", "velocity", "velocity_3d", "profiles",
            "flow_curve", "opening", "eta"} == set(written)
    assert all(path.is_file() and path.stat().st_size > 2000 for path in written.values())


def test_uniform_fields_say_so_with_their_value():
    result = solve_lcl(*rough(), LCLSettings(temperature=310.0))
    figure = Figure(figsize=(6, 4))
    post.draw_field(figure, result, "temperature", 0)
    assert "uniform field: 310 K" in figure.axes[0].get_title(loc="left")
    post.draw_field(figure, result, "speed", 0)
    assert "uniform" not in figure.axes[0].get_title(loc="left")
    post.draw_overview(figure, result, 0)
    titles = [axis.get_title(loc="left") for axis in figure.axes]
    assert "Temperature (K): uniform, 310" in titles
    assert sum("uniform" in title for title in titles) == 1


def test_height_map_shows_the_closed_cells():
    """A nodal field that is finite everywhere must not hide the contact zones."""

    closed = solve_lcl(*rough(contact=True))
    assert not closed.geometry.open_cells.all()
    figure = Figure(figsize=(6, 4))
    post.draw_field(figure, closed, "z_mid", 0)
    drawn = figure.axes[0].collections[0].get_array()
    assert int(np.ma.getmaskarray(drawn).sum()) == int((~closed.geometry.open_cells).sum())
    post.draw_field(figure, solve_lcl(*rough()), "z_mid", 0)
    assert not np.ma.getmaskarray(figure.axes[0].collections[0].get_array()).any()


def test_3d_view_reaches_the_last_node_of_a_large_grid():
    x, y = np.linspace(0.0, 2.0e-3, 162), np.linspace(0.0, 1.0e-3, 164)
    zmin = np.zeros((164, 162))
    result = solve_lcl(x, y, zmin, zmin + 1.0e-4)
    scale, _unit = post.length_unit(result)
    figure = Figure(figsize=(6, 4))
    post.draw_field(figure, result, "pressure", 0, view="surface")
    limits = figure.axes[0].xy_dataLim
    assert limits.x0 == pytest.approx(0.0, abs=1e-12) and limits.x1 == pytest.approx(2.0e-3 * scale)
    assert limits.y0 == pytest.approx(0.0, abs=1e-12) and limits.y1 == pytest.approx(1.0e-3 * scale)
