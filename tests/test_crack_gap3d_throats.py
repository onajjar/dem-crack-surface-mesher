"""Choking at a throat inside the crack, against a march of the thin-gap equations."""

from __future__ import annotations

import functools
import math
from pathlib import Path

import numpy as np
import pytest
from gap1d_reference import choked_flow, march

from dem_crack_mesher.flow.crack_gap3d import solve_crack_gap3d

MU, R, T = 1.831e-5, 287.05, 298.15
HIGH, LOW = 501325.0, 101325.0
WIDE = 0.001
BRAZILIAN = Path(__file__).resolve().parents[1] / "examples/deap/4_brazilian/reference"
Y = np.linspace(0.0, 0.05, 101)
_DIP = np.exp(-(((Y - 0.025) / 0.004) ** 2))
THROATS = {
    # name: (gap along the flow, turbulence, where the march may stop: after the throat)
    "middle": (1.5e-4 * (1 - 0.6 * _DIP), "auto", 0.0275),
    "narrow, laminar": (1.5e-4 * (1 - 0.8 * _DIP), "off", 0.0275),
    "widening": (6e-5 * (1 + 3 * np.clip(Y / 0.01 - 0.5, 0, 1)), "auto", 0.0075),
}


def solve(x, gap, outlet=LOW, **options):
    """A flat sheet, symmetric about z = 0, ``gap`` on (Y, x)."""

    options.setdefault("refinement", (1, 1))
    return solve_crack_gap3d(
        x, Y, -gap / 2, gap / 2, inlet_pressure=HIGH, outlet_pressure=outlet, **options
    )


@functools.cache
def strip(name, fine=1, outlet=LOW, tolerance=1e-5):
    gap, turbulence, _ = THROATS[name]
    return solve(
        np.array([0.0, WIDE]), np.stack([gap, gap], 1), outlet, turbulence=turbulence,
        refinement=(1, fine), tolerance=tolerance,
    )


@functools.cache
def marched(name):
    gap, turbulence, beyond = THROATS[name]
    y = np.linspace(0.0, 0.05, 301)
    flux, *_ = choked_flow(
        y, np.interp(y, Y, gap), HIGH, turbulent=turbulence == "auto", half_layers=14, rel=2e-4,
        beyond=beyond,
    )
    return flux * WIDE


def test_the_march_gives_the_cubic_law_for_slow_gas():
    y, flux = np.linspace(0.0, 0.05, 51), 2e-4
    passed, pressure, _ = march(y, np.full(51, 4e-5), flux, 2e5, half_layers=16)
    exact = math.sqrt(2e5**2 - 24 * MU * R * T * flux * 0.05 / 4e-5**3)
    assert passed.all()
    assert pressure[-1, 0] == pytest.approx(exact, rel=2e-3)


@pytest.mark.parametrize("name", THROATS)
def test_a_throat_inside_the_crack_chokes_at_the_marched_flow(name):
    """The march needs no downstream state: it ends where no more mass can pass."""

    result = strip(name, 2)
    assert result.converged
    assert result.mass_flow_kg_s == pytest.approx(marched(name), rel=0.02)
    assert result.mass_flow_out_kg_s == pytest.approx(result.mass_flow_kg_s, rel=1e-8)
    assert result.choked and result.choked_inside == pytest.approx(1.0, abs=1e-6)
    assert result.choked_share == pytest.approx(1.0, abs=1e-6) and result.choked_fraction == 0.0
    assert 0.9 < result.max_mach < 1.02
    assert any("speed of sound inside the crack" in message for message in result.warnings)


def test_the_error_of_a_choked_throat_falls_with_the_cell_size():
    error = [strip("narrow, laminar", n).mass_flow_kg_s / marched("narrow, laminar") - 1 for n in (1, 2)]
    assert 0 < error[1] < 0.7 * error[0]


def test_the_outlet_pressure_has_no_influence_behind_a_choked_throat():
    choked = strip("middle", tolerance=1e-6).mass_flow_kg_s
    for outlet in (6e4, 1.3e5):
        run = strip("middle", outlet=outlet, tolerance=1e-6)
        assert run.converged and run.choked_share > 0.999
        assert run.mass_flow_kg_s == pytest.approx(choked, rel=1e-4)
    subsonic = strip("middle", outlet=3.5e5, tolerance=1e-6)
    assert subsonic.converged
    assert subsonic.mass_flow_kg_s < 0.98 * choked
    assert not (subsonic.choked or subsonic.choked_inside or subsonic.choked_share)


def test_a_throat_across_part_of_the_width_chokes_only_its_part():
    """A closed line parts the sheet: left a throat, right plain plates that do not choke inside.
    Together they must give the sum of what each side gives alone."""

    throat, plain = THROATS["middle"][0], np.full(101, 6e-5)
    x = WIDE * np.arange(5.0)
    both = solve(x, np.stack([throat, throat, 0 * throat, plain, plain], 1))
    right = solve(x[:2], np.stack([plain, plain], 1)).mass_flow_kg_s
    left = strip("middle").mass_flow_kg_s
    assert both.converged
    assert both.mass_flow_kg_s == pytest.approx(left + right, rel=1e-4)
    assert both.choked
    assert both.choked_inside == pytest.approx(left / (left + right), rel=1e-3)


def test_an_oblique_throat_passes_the_flow_of_its_own_length():
    """The throat runs at an angle to the outlet, across the whole width: same flow per length of
    throat as a straight one, and all of it is counted as choked."""

    x = np.linspace(0.0, 0.01, 11)
    flow = {}
    for slope in (0.0, 0.5):
        away = (Y[:, None] - 0.025 - slope * (x - 0.005)) / math.hypot(1.0, slope)
        run = solve(x, 1.5e-4 * (1 - 0.7 * np.exp(-((away / 0.002) ** 2))))
        assert run.converged and run.max_mach < 1.02
        assert run.choked_inside == pytest.approx(1.0, abs=1e-3)
        flow[slope] = run.mass_flow_kg_s / math.hypot(1.0, slope)
    assert flow[0.5] == pytest.approx(flow[0.0], rel=0.02)


def test_a_throat_at_45_degrees_to_the_flow_is_reported_choked():
    """No edge lies along this throat: the flow is sonic before its part across an edge is."""

    x = np.linspace(0.0, 0.01, 11)
    away = (Y[:, None] - 0.025 - (x - 0.005)) / math.sqrt(2.0)
    result = solve(x, 1.5e-4 * (1 - 0.8 * np.exp(-((away / 0.002) ** 2))))
    assert result.converged and result.choked
    assert result.choked_inside == pytest.approx(1.0, abs=1e-3)


def test_a_real_crack_far_from_the_speed_of_sound_reports_no_choked_edge():
    """4_brazilian at 4 bar over: cells reach Mach 0.52.  Edges that the flow runs along, crossed by
    little gas or by layers going both ways, were once counted as choked."""

    names = ("xrange", "yrange", "zfit_zmin", "zfit_zmax")
    surface = [np.loadtxt(next(BRAZILIAN.glob(f"{n}_*.csv")), delimiter=",") for n in names]
    result = solve_crack_gap3d(
        *surface, inlet_pressure=HIGH, outlet_pressure=LOW, refinement=(1, 1), tolerance=1e-4
    )
    assert result.converged
    assert 0.4 < result.max_mach < 0.6
    assert result.choked_share == result.choked_inside == 0.0
    assert not result.choked
    assert not any("speed of sound" in message for message in result.warnings)


def test_gas_goes_round_a_throat_that_does_not_span_the_width():
    throat, plain = THROATS["middle"][0][:, None], 1.5e-4
    x = np.linspace(0.0, 0.01, 9)
    share = np.array([1, 1, 1, 1, 0.5, 0, 0, 0, 0])
    result = solve(x, throat * share + plain * (1 - share))
    assert result.converged
    assert result.mass_flow_out_kg_s == pytest.approx(result.mass_flow_kg_s, rel=1e-8)
    assert result.max_mach < 1.02
    without = 10 * solve(np.array([0.0, WIDE]), np.full((101, 2), plain)).mass_flow_kg_s
    beside = 0.5 * (10 * strip("middle").mass_flow_kg_s + without)
    # more than side by side without exchange, less than without the throat
    assert beside < result.mass_flow_kg_s < without


def test_a_run_without_a_steady_answer_says_so():
    gap = THROATS["middle"][0]
    stopped = solve(np.array([0.0, WIDE]), np.stack([gap, gap], 1), max_iterations=15)
    assert not stopped.converged
    assert any("not converged" in message for message in stopped.warnings)
