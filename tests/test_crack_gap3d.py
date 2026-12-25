"""Checks of the thin-gap Navier-Stokes solver against exact, published and direct solutions."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest
from gap2d_reference import channel_pressure_drop
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from dem_crack_mesher.flow.crack_gap3d import (
    Gap3DSettings,
    bend_loss_coefficient,
    solve_crack_gap3d,
)

MU, R, T = 1.831e-5, 287.05, 298.15
P1 = 101325.0
EXAMPLES = Path(__file__).resolve().parents[1] / "examples" / "deap"


def plates(gap=40e-6, length=0.05, width=0.01, ny=21, nx=4, slope_x=0.0, slope_y=0.0, y=None):
    x = np.linspace(0.0, width, nx)
    y = np.linspace(0.0, length, ny) if y is None else y
    z = slope_x * x[None, :] + slope_y * y[:, None]
    vertical = gap * math.sqrt(1.0 + slope_x**2 + slope_y**2)
    return x, y, z, z + vertical


def reference_surface(case):
    folder = EXAMPLES / case / "reference"
    return [
        np.loadtxt(next(folder.glob(name + "_*.csv")), delimiter=",")
        for name in ("xrange", "yrange", "zfit_zmin", "zfit_zmax")
    ]


def solve(surface, pin, pout=P1, **options):
    options.setdefault("refinement", (1, 1))
    return solve_crack_gap3d(*surface, inlet_pressure=pin, outlet_pressure=pout, **options)


# ---------------------------------------------------------------- exact solutions
def test_parallel_plates_give_the_exact_parabola_and_flow():
    surface = plates()
    result = solve(surface, P1 + 100.0, fluid="incompressible", density=1.2, tolerance=1e-10)
    exact = 1.2 * 40e-6**3 / (12 * MU) * 100.0 / 0.05 * 0.01
    assert result.converged
    assert result.mass_flow_kg_s == pytest.approx(exact, rel=1e-7)
    s = result.layer_edges
    mean = exact / (1.2 * 40e-6 * 0.01)
    parabola = 6 * np.diff(s**2 / 2 - s**3 / 3) / np.diff(s) * mean
    assert np.allclose(result.layer_velocity[:, 10, 1, 1], parabola, rtol=1e-6)


@pytest.mark.parametrize("slope", [(0.0, 1.0), (1.0, 0.0), (0.8, 1.1)])
def test_tilted_plane_equals_the_exact_oblique_lubrication_strip(slope):
    # Long in y, closed at the sides: far from the ends the flow follows the side walls.
    sx, sy = slope
    result = solve(
        plates(length=0.1, width=0.002, ny=61, nx=5, slope_x=sx, slope_y=sy),
        P1 + 50.0, fluid="incompressible", density=1.2, tolerance=1e-9,
    )
    root = 1 + sx**2 + sy**2
    # Channel of true length L sqrt(1+sy^2) and perpendicular width W sqrt(root/(1+sy^2)).
    exact = 1.2 * 40e-6**3 / (12 * MU) * 50.0 * 0.002 / 0.1 * math.sqrt(root) / (1 + sy**2)
    assert result.converged
    assert result.mass_flow_kg_s == pytest.approx(exact, rel=0.01 if sx * sy else 1e-6)


# ---------------------------------------------------------------- published entrance flow
def test_entrance_pressure_loss_and_length_match_published_values():
    """Shah & London, Laminar Flow Forced Convection in Ducts (1978), parallel plates:
    incremental pressure drop K(inf) = 0.674, 99 % centreline length x / (Dh Re) = 0.011
    (boundary-layer solutions; Bodoia & Osterle 1961 give 0.676 and 0.011)."""

    gap, rho, reynolds, reduced = 1e-4, 1.2, 1000.0, 0.05
    dh = 2 * gap
    velocity = reynolds * MU / (rho * dh)
    y = reduced * dh * reynolds * np.linspace(0, 1, 121) ** 2.5
    drop = 0.5 * rho * velocity**2 * (1 + 96 * reduced + 0.674)
    result = solve(
        plates(gap=gap, width=1e-3, nx=2, y=y), P1 + drop, fluid="incompressible", density=rho,
        inlet="reservoir", tolerance=1e-7, max_iterations=400,
    )
    mean = result.mass_flow_kg_s / (rho * gap * 1e-3)
    re = rho * mean * dh / MU
    k_inf = drop / (0.5 * rho * mean**2) - 1 - 96 * y[-1] / (dh * re)
    assert result.converged
    assert k_inf == pytest.approx(0.674, rel=0.02)
    centre = result.layer_velocity[result.layer_velocity.shape[0] // 2, :, 0, 1]
    centre = centre / centre[-1]
    at = np.argmax(centre > 0.99)
    length = np.interp(0.99, centre[at - 1 : at + 1], 0.5 * (y[1:] + y[:-1])[at - 1 : at + 1])
    assert length / (dh * re) == pytest.approx(0.011, rel=0.06)


# ---------------------------------------------------------------- fast gas
def isothermal_channel_flow(gap, length, pin, pout, beta=1.2):
    """Mass flow per width from d(p + beta G^2 RT/p)/dy = -12 mu G RT / (p gap^2), G = m'/gap."""

    def excess(flux):
        end = max(pout, flux * math.sqrt(beta * R * T))
        if end >= pin:
            return -length
        run = solve_ivp(
            lambda p, _: [-(1 - beta * flux**2 * R * T / p**2) * p * gap**2 / (12 * MU * flux * R * T)],
            (pin, end), [0.0], rtol=1e-10, atol=1e-14,
        )
        return run.y[0, -1] - length

    return gap * brentq(excess, 1e-3, pin / math.sqrt(beta * R * T))


def test_isothermal_five_to_one_bar_channel_tends_to_the_ode():
    """The ODE takes the profile as a parabola, which is exact only as Re h / L goes to 0; the solver
    does not, so its (lower) flow must close in on the ODE as the channel gets longer."""

    gap, errors = 70e-6, []
    for length in (0.05, 0.2, 0.8):
        y = length * (1 - (1 - np.linspace(0, 1, 81)) ** 2)
        surface = plates(gap=gap, nx=2, y=y)
        result = solve(surface, 501325.0, gas_temperature="wall", turbulence="off")
        assert result.converged
        exact = 0.01 * isothermal_channel_flow(gap, length, 501325.0, P1)
        errors.append(1 - result.mass_flow_kg_s / exact)
    assert 0.03 > errors[0] > 2 * errors[1] > 4 * errors[2]
    assert abs(errors[2]) < 0.002


def fast_channel():
    y = 0.01 * (1 - (1 - np.linspace(0, 1, 61)) ** 2)
    return plates(gap=60e-6, nx=2, y=y)


def test_flow_stops_rising_once_the_outlet_is_choked():
    # 100 times stricter than the default, so more steps than the default allows
    options = dict(turbulence="off", tolerance=1e-7, max_iterations=600)
    deep = solve(fast_channel(), 501325.0, 1e4, **options)
    critical = deep.outlet_pressure[0]
    assert deep.choked and deep.converged
    flow = {}
    for ratio in (1.3, 1.02, 0.98, 0.5):
        run = solve(fast_channel(), 501325.0, ratio * critical, **options)
        assert run.converged
        assert run.choked == (ratio < 1)
        flow[ratio] = run.mass_flow_kg_s / deep.mass_flow_kg_s
    assert flow[1.3] < flow[1.02] < 1.0001
    assert flow[0.98] == pytest.approx(1.0, abs=1e-5)
    assert flow[0.5] == pytest.approx(1.0, abs=1e-5)
    assert 0.8 < deep.max_mach <= 1.0
    # below the loss-free nozzle fed at the same edge pressure and moving at the resolved entry speed
    ideal = 501325.0 * 60e-6 * 0.01 * math.sqrt(1.4 / (R * T))
    assert deep.mass_flow_kg_s < ideal


def test_total_temperature_is_uniform_at_prandtl_one():
    """Crocco's relation: with Pr = 1 and walls at the supply total temperature, cp T + u^2/2 is
    constant everywhere, however fast the gas."""

    cp = 1004.4
    result = solve(fast_channel(), 501325.0, turbulence="off", thermal_conductivity=MU * cp)
    total = result.layer_temperature + (result.layer_velocity**2).sum(-1) / (2 * cp)
    assert result.layer_temperature.min() < T - 20
    assert np.allclose(total, T, atol=0.01)


def test_cooling_raises_the_choked_flow_by_less_than_the_ideal_nozzle_ratio():
    """Loss-free choked flow is 0.6847 p0/sqrt(RT) adiabatic and 0.6065 isothermal: ratio 1.129."""

    solved = solve(fast_channel(), 501325.0, turbulence="off")
    wall = solve(fast_channel(), 501325.0, turbulence="off", gas_temperature="wall")
    assert np.all(wall.layer_temperature == T)
    assert 1.0 < solved.mass_flow_kg_s / wall.mass_flow_kg_s < 1.129


# ---------------------------------------------------------------- bends
def test_wavy_channel_matches_a_direct_2d_navier_stokes_solution():
    """Facets 25 gaps long, turns of 27 to 51 degrees; none of these bends is in the loss table."""

    slopes = np.array([0.0, 0.5, -0.25, 0.75, 0.0])
    corners = np.arange(6) * 25.0
    heights = np.concatenate([[0.0], np.cumsum(slopes * 25.0)])
    reynolds = [50.0, 100.0, 200.0, 300.0]
    drops = channel_pressure_drop(corners, heights, 1.0, reynolds)
    z = np.stack([heights, heights], 1)
    error = {}
    for reynolds_h, drop in zip(reynolds, drops):
        for bends in (True, False):
            result = solve(
                (np.array([0.0, 1.0]), corners, z, z + 1.0), 100.0 + drop, 100.0,
                fluid="incompressible", density=1.0, dynamic_viscosity=1 / reynolds_h,
                refinement=(1, 12), bend_losses=bends, tolerance=1e-6,
            )
            assert result.converged
            error[reynolds_h, bends] = result.mass_flow_kg_s - 1
        assert abs(error[reynolds_h, True]) < 0.015
    # The plain thin-gap form drifts away as inertia grows; the bend losses hold it.
    assert error[300.0, False] > 0.02
    assert error[300.0, False] > 2 * abs(error[300.0, True])


def test_bend_loss_table_is_monotone_and_vanishes_without_a_bend():
    turns = np.array([0.0, 5.0, 10.0, 30.0, 60.0, 90.0, 120.0])
    values = bend_loss_coefficient(turns, np.full(7, 200.0))
    assert values[0] == 0.0
    assert np.all(np.diff(values) > 0)
    assert bend_loss_coefficient(60.0, 200.0) == pytest.approx(0.252, abs=0.002)
    assert bend_loss_coefficient(60.0, 5000.0) == bend_loss_coefficient(60.0, 500.0)


# ---------------------------------------------------------------- past steady laminar flow
def test_turbulent_closure_reproduces_dean_friction_and_is_flagged():
    """Dean (1978): Cf = 0.073 Re_h^-0.25, Re_h on the full gap."""

    gap, rho, reynolds_h = 1e-4, 1.2, 6000.0
    velocity = reynolds_h * MU / (rho * gap)
    drop = 0.073 * reynolds_h**-0.25 * rho * velocity**2 / gap * 0.02
    result = solve(
        plates(gap=gap, length=0.02, nx=2), 1e7 + drop, 1e7, fluid="incompressible", density=rho,
        layers=32, stretching=2.0,
    )
    assert result.max_reynolds == pytest.approx(2 * reynolds_h, rel=0.05)
    assert any("2300" in message for message in result.warnings)
    laminar = solve(
        plates(gap=gap, length=0.02, nx=2), 1e7 + drop, 1e7, fluid="incompressible", density=rho,
        turbulence="off",
    )
    assert laminar.mass_flow_kg_s > 2 * result.mass_flow_kg_s
    assert any("2300" in message for message in laminar.warnings)


# ---------------------------------------------------------------- real surface
@pytest.fixture(scope="module")
def large():
    return reference_surface("2_large")


def test_mass_is_conserved_and_layers_and_grid_converge(large):
    base = solve(large, 201325.0, refinement=(1, 4))
    layers = solve(large, 201325.0, refinement=(1, 4), layers=40)
    grid = solve(large, 201325.0, refinement=(1, 8))
    for result in (base, layers, grid):
        assert result.converged
        assert result.mass_flow_out_kg_s == pytest.approx(result.mass_flow_kg_s, rel=1e-8)
    assert base.max_cell_imbalance < 1e-7
    assert base.mass_flow_kg_s == pytest.approx(layers.mass_flow_kg_s, rel=0.01)
    assert base.mass_flow_kg_s == pytest.approx(grid.mass_flow_kg_s, rel=0.015)


def test_the_answer_does_not_depend_on_damping_or_layer_count():
    """Gap varying along and across the flow: under-relaxation written into the momentum equation
    once shifted the edge flows here by an amount growing with the square of the layer count."""

    x = y = np.linspace(0.0, 0.05, 13)
    wave = np.sin(80 * np.pi * x[None, :]) * np.sin(80 * np.pi * y[:, None])
    half = 4.5e-5 * (1 + 0.2 * wave)
    flows = [
        solve((x, y, -half, half), 201325.0, relaxation=relaxation, layers=layers, tolerance=1e-7)
        .mass_flow_kg_s
        for relaxation, layers in ((1.0, 12), (0.6, 12), (0.6, 36))
    ]
    assert flows[1] == pytest.approx(flows[0], rel=1e-5)
    assert flows[2] == pytest.approx(flows[0], rel=2e-3)


def test_flow_directions_are_equivalent(large):
    x, y, lower, upper = large
    forward = solve(large, 201325.0, refinement=(1, 2))
    turned = solve((y.T, x.T, lower.T, upper.T), 201325.0, refinement=(2, 1), flow_direction="+x")
    mirrored = solve((x, y, lower[::-1], upper[::-1]), 201325.0, refinement=(1, 2), flow_direction="-y")
    assert turned.mass_flow_kg_s == pytest.approx(forward.mass_flow_kg_s, rel=1e-6)
    assert mirrored.mass_flow_kg_s == pytest.approx(forward.mass_flow_kg_s, rel=1e-6)
    assert forward.face_mass_flux[..., 1].mean() > 0 > mirrored.face_mass_flux[..., 1].mean()
    assert np.allclose(
        turned.face_mass_flux[..., 0].T, forward.face_mass_flux[..., 1], rtol=1e-3, atol=1e-6
    )


def test_contact_is_closed_and_a_blocked_crack_gives_zero():
    x, y, lower, upper = plates(nx=6)
    upper = upper.copy()
    upper[8:12, 2:4] = lower[8:12, 2:4]
    part = solve((x, y, lower, upper), 201325.0)
    assert part.converged
    assert 0 < part.mass_flow_kg_s < solve(plates(nx=6), 201325.0).mass_flow_kg_s
    assert np.isnan(part.face_pressure[9, 2])
    upper[10] = lower[10]
    shut = solve((x, y, lower, upper), 201325.0)
    assert shut.mass_flow_kg_s == 0.0
    assert any("no open path" in message for message in shut.warnings)


@pytest.mark.parametrize(
    "options",
    [{"inlet": "x"}, {"layers": 3}, {"refinement": (0, 1)}, {"flow_direction": "y"},
     {"gas_temperature": "x"}, {"turbulence": "x"}, {"fluid": "incompressible"}],
)
def test_bad_settings_are_refused(options):
    with pytest.raises(ValueError, match="crack_gap3d"):
        solve(plates(), 2e5, **options)
    with pytest.raises(ValueError, match="crack_gap3d"):
        Gap3DSettings(inlet_pressure=1e5, outlet_pressure=2e5).validated()
