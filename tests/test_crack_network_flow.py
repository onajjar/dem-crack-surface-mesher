"""Compressible thin-gap flow over a CrackNetwork, checked against theory derived here.

The one-dimensional references integrate the isothermal momentum balance

    d(beta G^2 R T / p) / ds + h dp/ds + 2 tau_wall = 0,     G = rho u h,

written as ds/dp, which stays regular at the sonic point, from the outlet to the
inlet.  Nothing in the references is imported from the solver.
"""

import math
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

import dem_crack_mesher.flow.crack_network_flow as flow_module
from dem_crack_mesher.flow.crack_gap3d import bend_loss_coefficient
from dem_crack_mesher.flow.crack_network import CrackNetwork, from_surface
from dem_crack_mesher.flow.crack_network_flow import NetworkFlowSettings, solve_network_flow

ROOT = Path(__file__).resolve().parents[1]
MU, RT, GAMMA = 1.831e-5, 287.05 * 298.15, 1.4
HIGH, LOW = 501325.0, 101325.0


# --------------------------------------------------------------------------- geometry
def plate(length, width, gap, ny=20, nx=3, slope=0.0):
    """Flat or tilted sheet, flow along +y; ``gap`` is a number or a function of y."""

    x, y = np.linspace(0.0, width, nx), np.linspace(0.0, length, ny + 1)
    opening = np.array([gap(value) if callable(gap) else gap for value in y])
    opening = np.repeat(opening[:, None], nx, axis=1) * math.hypot(1.0, slope)
    mid = np.repeat(slope * y[:, None], nx, axis=1)
    return from_surface(x, y, mid - opening / 2, mid + opening / 2)


def rough(contact=True, n=19):
    rng = np.random.default_rng(7)
    x, y = np.linspace(0.0, 0.05, n), np.linspace(0.0, 0.05, n)
    gx, gy = np.meshgrid(x, y)
    mid = 2.0e-3 * np.sin(150.0 * gx) * np.cos(130.0 * gy)
    gap = 1.0e-4 * (1.0 + 0.4 * np.sin(200.0 * gx + 1.0) * np.sin(170.0 * gy))
    gap += 1.0e-5 * rng.random(gap.shape)
    if contact:
        gap[4:7, 3:9] = 0.0
        gap[10:15, 11:16] = 0.0
        gap[12, 13] = 1.0e-4  # pocket enclosed by contact
    return from_surface(x, y, mid - gap / 2, mid + gap / 2)


def polar_sheet(r_in, r_out, nr, nt, angle=2.0 * np.pi, gap=lambda r: 1.0e-4):
    """Annulus (closed ring for a full turn); returns network pieces to be tagged."""

    ring = math.isclose(angle, 2.0 * np.pi)
    r = np.geomspace(r_in, r_out, nr + 1)
    theta = np.linspace(0.0, angle, nt + 1)[: nt if ring else None]
    columns = len(theta)
    gr, gt = np.meshgrid(r, theta, indexing="ij")
    vertices = np.column_stack(((gr * np.cos(gt)).ravel(), (gr * np.sin(gt)).ravel(), 0 * gr.ravel()))
    number = np.arange(gr.size).reshape(gr.shape)
    turn = np.roll(number, -1, axis=1) if ring else number[:, 1:]
    here = number if ring else number[:, :-1]
    faces = np.stack((here[:-1], turn[:-1], turn[1:], here[1:]), axis=2).reshape(-1, 4)
    inner, outer = gap(r[:-1]), gap(r[1:])
    gaps = np.stack([np.broadcast_to(v, nr) for v in (inner, inner, outer, outer)], axis=1)
    gaps = np.repeat(gaps, here.shape[1], axis=0)
    sides = {
        "inner": np.column_stack((here[0], turn[0])),
        "outer": np.column_stack((here[-1], turn[-1])),
        "start": np.column_stack((number[:-1, 0], number[1:, 0])),
        "end": np.column_stack((number[:-1, columns - 1], number[1:, columns - 1])),
    }
    return vertices, faces, gaps, sides


def load_example(folder, stem):
    names = ("xrange", "yrange", "zfit_zmin", "zfit_zmax")
    return [np.loadtxt(ROOT / folder / f"{n}_{stem}.csv", delimiter=",") for n in names]


EXAMPLES = {
    "input": ("examples/input", "ti60_crpa1_smfa5_numsp50_opmin1"),
    "brazilian": ("examples/deap/4_brazilian/reference", "ti85_crpa1_smfa5_numsp50_opmin1000"),
    "large": ("examples/deap/2_large/reference", "ti100_crpa1_smfa10_numsp20_opmin10000"),
}


# ------------------------------------------------------------------- 1D references
def friction_ratio(reynolds):
    """Wall friction over its laminar value: Churchill (1977) at Jones' 2/3 Re."""

    equivalent = 2.0 / 3.0 * reynolds
    a = (2.457 * math.log((equivalent / 7.0) ** 0.9)) ** 16
    b = (37530.0 / equivalent) ** 16
    factor = 8.0 * ((8.0 / equivalent) ** 12 + (a + b) ** -1.5) ** (1.0 / 12.0)
    return factor * equivalent / 64.0


def inlet_pressure_of(flux, length, gap, beta, p_out, ratio=lambda re: 1.0, slope=0.0, width=None):
    """Static inlet pressure that drives ``flux`` (kg/s/m at the outlet).

    ``gap + slope * distance`` is the gap at a distance from the outlet; ``width``
    is an optional function of that distance (stream-tube width, 1 at the outlet).
    """

    area = lambda s: 1.0 if width is None else width(s)  # noqa: E731

    def gradient(s, p):
        # upstream coordinate s: h dp/ds = 2 tau + d(beta G^2 RT/(p h) w)/(w ds)
        h, w = gap + slope * s, area(s)
        g = flux / w
        d_ln_hw = slope / h + (area(s + 1e-7) - area(s - 1e-7)) / (2e-7 * w)
        inertia = beta * g * g * RT / (p * h)
        shear = 12.0 * MU * g * RT * ratio(2.0 * g / MU) / (p * h * h)
        return (shear + inertia * d_ln_hw) / (h - inertia / p)

    p_exit = max(p_out, flux * math.sqrt(beta * RT) / gap * (1.0 + 1.0e-12))
    # integrate s(p) until the length is covered
    end = lambda p, s: s[0] - length  # noqa: E731
    end.terminal = True
    with np.errstate(all="ignore"):
        run = solve_ivp(
            lambda p, s: [1.0 / gradient(s[0], p)],
            (p_exit * (1 + 1e-9), 1e9),
            [0.0],
            events=end,
            rtol=1e-9,
            atol=1e-13,
            method="LSODA",
        )
    return float(run.t_events[0][0]) if len(run.t_events[0]) else 1.0e9  # flux too high


def reference_flux(length, gap, beta, p_in=HIGH, p_out=LOW, **options):
    creeping = gap**3 * p_in**2 / (24.0 * MU * RT * length)
    ceiling = min(3.0 * creeping, p_in * gap / math.sqrt(beta * RT)) * 1.0001
    return brentq(
        lambda g: inlet_pressure_of(g, length, gap, beta, p_out, **options) - p_in,
        1e-6 * ceiling, ceiling, xtol=1e-14, rtol=1e-9,
    )


def isothermal_mach_limit(beta):  # gas kept at wall temperature (fixed beta)
    return 1.0 / math.sqrt(GAMMA * beta)


# ------------------------------------------------------------------- creeping flow
@pytest.mark.parametrize("slope", [0.0, 1.5])
def test_parallel_plates_at_low_pressure_are_exact(slope):
    length, width, gap = 0.05, 0.11, 1.0e-4
    drop = 0.5
    result = solve_network_flow(
        plate(length, width, gap, slope=slope),
        NetworkFlowSettings(inlet_pressure=LOW + drop, outlet_pressure=LOW),
    )
    path = length * math.hypot(1.0, slope)
    exact = width * gap**3 * ((LOW + drop) ** 2 - LOW**2) / (24.0 * MU * RT * path)
    assert result.mass_flow_kg_s == pytest.approx(exact, rel=2.0e-6)
    assert result.converged and not result.choked
    assert result.max_reynolds == pytest.approx(2.0 * exact / width / MU, rel=1e-5)


def test_creeping_gas_with_a_large_pressure_ratio_follows_the_p_squared_law():
    length, width, gap = 0.05, 0.02, 2.0e-6
    network = plate(length, width, gap, ny=7)
    result = solve_network_flow(network, NetworkFlowSettings())
    exact = width * gap**3 * (HIGH**2 - LOW**2) / (24.0 * MU * RT * length)
    assert result.mass_flow_kg_s == pytest.approx(exact, rel=1e-5)
    # mean of sqrt(P) over every face, P linear along the flow
    square = HIGH**2 + np.arange(8) / 7 * (LOW**2 - HIGH**2)
    mean = 2.0 / 3.0 * np.diff(square**1.5) / np.diff(square)
    assert result.face_pressure_pa[::2] == pytest.approx(mean, rel=1e-3)
    # face flux points down the pressure gradient (+y)
    assert result.face_mass_flux[:, 1] == pytest.approx(np.full(14, exact / width), rel=1e-5)
    assert np.abs(result.face_mass_flux[:, [0, 2]]).max() < 1e-9 * exact / width


# ---------------------------------------------------------------- compressible channel
@pytest.mark.parametrize(
    ("length", "gap", "beta", "laminar"),
    [(0.05, 4.0e-5, 1.2, True), (0.01, 2.5e-5, 1.2, True), (0.05, 3.0e-4, 1.02, False)],
)
def test_channel_with_acceleration_matches_the_integrated_momentum_balance(
    length, gap, beta, laminar
):
    settings = NetworkFlowSettings(momentum_coefficient=beta)
    result = solve_network_flow(plate(length, 0.01, gap, ny=60), settings)
    ratio = (lambda re: 1.0) if laminar else friction_ratio
    exact = reference_flux(length, gap, beta, ratio=ratio)
    if laminar:
        assert 2.0 * exact / MU < 1500.0
    else:
        assert 2.0 * exact / MU > 4000.0
    assert result.mass_flow_kg_s / 0.01 == pytest.approx(exact, rel=2.0e-3)
    assert result.max_mach <= isothermal_mach_limit(beta) * (1 + 1e-12)


@pytest.mark.parametrize("slope", [-4.0e-4, 4.0e-4])
def test_converging_and_diverging_gaps_match_the_integrated_momentum_balance(slope):
    length, beta, middle = 0.05, 1.2, 4.0e-5
    # slope: gap growth per metre towards the inlet
    exit_gap = middle - slope * length / 2
    network = plate(length, 0.01, lambda y: exit_gap + slope * (length - y), ny=60)
    result = solve_network_flow(network, NetworkFlowSettings(momentum_coefficient=beta))
    exact = reference_flux(length, exit_gap, beta, slope=slope)
    assert result.mass_flow_kg_s / 0.01 == pytest.approx(exact, rel=3.0e-3)


def test_default_profile_is_the_parabola_when_slow():
    network = plate(0.02, 0.01, 3.0e-5, ny=40)
    flows = [
        solve_network_flow(
            network, NetworkFlowSettings(inlet_pressure=LOW + 2000.0, momentum_coefficient=beta)
        ).mass_flow_kg_s
        for beta in (None, 1.2)
    ]
    assert flows[0] == pytest.approx(flows[1], rel=1e-5)


def test_other_gases_are_told_that_the_profile_is_that_of_air():
    network, text = plate(0.02, 0.01, 3.0e-5, ny=10), "computed for air"
    for gamma, beta, told in ((1.4, None, False), (1.3, None, True), (1.3, 1.2, False)):
        settings = NetworkFlowSettings(heat_capacity_ratio=gamma, momentum_coefficient=beta)
        result = solve_network_flow(network, settings)
        assert any(text in warning for warning in result.warnings) == told


def test_gap_step_keeps_the_total_pressure():
    """Two plates in series, different gaps: p + dynamic head is continuous."""

    lengths, gaps, beta = (0.02, 0.02), (4.5e-5, 3.5e-5), 1.2
    network = plate(0.04, 0.01, 1.0e-4, ny=80)
    gap = np.repeat(np.repeat(gaps, 40)[:, None], 2, axis=1).reshape(-1, 1)
    network = CrackNetwork(network.vertices, network.faces, np.tile(gap, 4), network.edge_tags)
    result = solve_network_flow(network, NetworkFlowSettings(momentum_coefficient=beta))

    def head(flux, p, h):
        return RT * math.log(p) + 0.5 * beta * (flux * RT / (p * h)) ** 2

    def mismatch(flux):
        after = inlet_pressure_of(flux, lengths[1], gaps[1], beta, LOW)
        target = head(flux, after, gaps[1])
        sonic = flux * math.sqrt(beta * RT) / gaps[0]
        before = brentq(lambda p: head(flux, p, gaps[0]) - target, sonic, 1e8)
        return inlet_pressure_of(flux, lengths[0], gaps[0], beta, before) - HIGH

    guess = reference_flux(0.04, 3.5e-5, beta)
    exact = brentq(mismatch, 0.5 * guess, 3.0 * guess, rtol=1e-9)
    assert result.mass_flow_kg_s / 0.01 == pytest.approx(exact, rel=3.0e-3)


# ------------------------------------------- laminar profile on the way to choking
def march_thin_gap(steps, n=50, start=30.0, stop=0.755, taper=0.0, turn=None):
    """Laminar gap flow with walls at ``T_w``, from creeping flow to bulk Mach 1.

    With ``U = u / c``, ``c = sqrt(R T_w)``, ``t = T / T_w``, ``P = p h / (G c)``,
    ``Y = y / h``, ``X = s mu / (G h)``, ``q = P U / t`` and ``k = (gamma - 1) / gamma``:

        q U_X + W U_Y = -P_X + U_YY,      W = -integral of q_X,      mean(q) = 1,
        q t_X + W t_Y = k (U P_X + U_Y^2) + t_YY / Pr,               t(wall) = 1.

    Below ``P = turn`` the gap is ``H = 1 + taper * (X - X_turn)`` times ``h``: then
    ``q = P H U / t``, pressure terms gain ``H`` and diffusion and heating ``1 / H``.
    The pressure is stepped down, implicitly; the step in X is the unknown that keeps
    the mass flow.  Columns: P, X, momentum flux, wall friction, total enthalpy flux,
    wall heat flux.
    """

    k, pr = (GAMMA - 1.0) / GAMMA, MU * 1004.4 / 0.0261
    size = n + 1
    z = np.linspace(0.0, 1.0, size)
    y = 0.5 * (1.0 - np.tanh(3.0 * (1.0 - z)) / np.tanh(3.0))  # wall to centre
    d = np.diff(y)
    weight = np.r_[d, 0.0] / 2 + np.r_[0.0, d] / 2
    slope = (np.eye(size)[1:] - np.eye(size)[:-1]) / d[:, None]  # between the points
    spread = -(slope * d[:, None]).T / weight[:, None]  # divergence of a flux between points
    share = 0.5 * (np.eye(size)[1:] + np.eye(size)[:-1]).T * d / weight[:, None]
    slope_at = np.zeros((size, size))
    for j in range(1, n):
        slope_at[j] = (d[j] * slope[j - 1] + d[j - 1] * slope[j]) / (d[j - 1] + d[j])
    at_wall = slope[0] - (slope[1] - slope[0]) * d[0] / (d[0] + d[1])
    second = spread @ slope
    integral = np.tril(np.tile(weight, (size, 1)), -1) + np.diag(np.r_[0.0, d] / 2)
    old_p, old_t, length = start, np.ones(size), 0.0
    old_u = y * (1.0 - y)
    old_u = old_u / (2.0 * start * (weight @ old_u))
    step, rows, old_gap, at_turn = None, [], 1.0, None
    levels = np.geomspace(start, stop, steps + 1)[1:]
    if turn is not None:
        levels = np.r_[np.geomspace(start, turn, steps)[1:], np.geomspace(turn, stop, steps)[1:]]
    for p in levels:
        old_q, drop = old_p * old_gap * old_u / old_t, p - old_p
        if at_turn is None and turn is not None and old_p <= turn * (1.0 + 1e-12):
            at_turn = length

        def gap_after(step):
            return 1.0 if at_turn is None else 1.0 + taper * (length + step - at_turn)

        def balances(u, t, step):
            wide = gap_after(step)
            q = p * wide * u / t
            cross = -integral @ (q - old_q)
            heat = share @ (slope @ u) ** 2
            r_u = q * (u - old_u) + cross * (slope_at @ u) + wide * drop - step / wide * (second @ u)
            r_t = q * (t - old_t) + cross * (slope_at @ t)
            r_t -= k * (wide * u * drop + step / wide * heat) + step / wide / pr * (second @ t)
            r_u[0], r_t[0] = u[0], t[0] - 1.0
            return np.r_[r_u, r_t, 2 * (weight @ q) - 1.0]

        step = (old_p**2 - p**2) / 24.0 if step is None else step
        u, t = old_u * old_p / p, old_t.copy()
        for _ in range(30):
            wide = gap_after(step)
            q = p * wide * u / t
            q_u, q_t = np.diag(p * wide / t), np.diag(-q / t)
            cross = -integral @ (q - old_q)
            u_y, t_y, shear = slope_at @ u, slope_at @ t, slope @ u
            uu = np.diag(q) + np.diag(u - old_u) @ q_u + cross[:, None] * slope_at
            uu -= u_y[:, None] * (integral @ q_u) + step / wide * second
            ut = np.diag(u - old_u) @ q_t - u_y[:, None] * (integral @ q_t)
            tu = np.diag(t - old_t) @ q_u - t_y[:, None] * (integral @ q_u)
            tu -= k * wide * drop * np.eye(size)
            tu -= 2.0 * k * step / wide * share @ (shear[:, None] * slope)
            tt = np.diag(q) + np.diag(t - old_t) @ q_t + cross[:, None] * slope_at
            tt -= t_y[:, None] * (integral @ q_t) + step / wide / pr * second
            full = np.zeros((2 * size + 1, 2 * size + 1))
            full[:-1, :-1] = np.block([[uu, ut], [tu, tt]])
            full[-1, :-1] = np.r_[2 * weight * p * wide / t, -2 * weight * q / t]
            full[0], full[size] = np.eye(2 * size + 1)[[0, size]]
            small = 1e-6 * step
            full[:, -1] = balances(u, t, step + small) - balances(u, t, step - small)
            full[:, -1] /= 2.0 * small
            right = balances(u, t, step)
            change = np.linalg.solve(full, -right)
            u, t, step = u + change[:size], t + change[size:-1], step + change[-1]
            if np.abs(change).max() < 1e-10:
                break
        assert step > 0.0
        old_gap = gap_after(step)
        length, q = length + step, p * old_gap * u / t
        old_u, old_t, old_p = u, t, p
        momentum, enthalpy = 2 * (weight @ (q * u)), 2 * (weight @ (q * (t + k * u * u / 2)))
        rows.append((p, length, momentum, 2 * (at_wall @ u), enthalpy, 2 * (at_wall @ t) / pr))
    return np.array(rows)


@pytest.fixture(scope="module")
def thin_gap():
    coarse, fine = march_thin_gap(150), march_thin_gap(300)
    return coarse, fine


def test_the_marched_reference_closes_its_momentum_and_energy_balances(thin_gap):
    gaps = []
    for rows in thin_gap:
        p, x, momentum, friction, enthalpy, heat = rows.T
        step = np.diff(x)
        push = np.sum(np.diff(momentum) + np.diff(p) + friction[1:] * step) / (p[0] - p[-1])
        energy = np.sum(np.diff(enthalpy) + heat[1:] * step)
        gaps.append((abs(push), abs(energy)))
    assert gaps[1][0] < 1e-5  # exact step by step
    assert gaps[1][1] < 0.002 and gaps[1][1] < 0.6 * gaps[0][1]  # first-order step error


@pytest.mark.parametrize(
    ("group", "outlet", "choked"),
    [(0.05, LOW, True), (0.1, LOW, True), (0.1, 0.5 * HIGH, False), (0.4, LOW, False)],
)
def test_laminar_plates_near_choking_match_the_marched_equations(thin_gap, group, outlet, choked):
    """``group = L mu c / (p_in h^2)`` fixes the flow; no closure is involved."""

    pressures = thin_gap[1][1::2, 0]
    lengths = 2.0 * thin_gap[1][1::2, 1] - thin_gap[0][:, 1]
    speed, gap = math.sqrt(RT), 1.8e-5
    length = group * HIGH * gap**2 / (MU * speed)
    place = PchipInterpolator(pressures[::-1], lengths[::-1])

    def covered(inlet):  # inlet = p_in h / (G c); the last row is bulk Mach 1
        return place(max(pressures[-1], inlet * outlet / HIGH)) - place(inlet) - group * inlet

    exact = HIGH * gap / speed / brentq(covered, 1.01 * pressures[-1], 25.0)
    assert 2.0 * exact / MU < 1600.0  # laminar
    result = solve_network_flow(
        plate(length, 0.01, gap, ny=80), NetworkFlowSettings(outlet_pressure=outlet)
    )
    assert result.choked == choked
    assert result.max_mach <= 1.0
    assert result.mass_flow_kg_s / 0.01 == pytest.approx(exact, rel=4.0e-3)


@pytest.mark.parametrize(("taper", "stop"), [(0.4, 1.0), (-0.4, 2.0)])
def test_laminar_tapered_gaps_match_the_marched_equations(taper, stop):
    """The gas also speeds up or slows down because the gap changes."""

    turn, gap = 5.0, 2.0e-5
    coarse, fine = (march_thin_gap(n, stop=stop, taper=taper, turn=turn) for n in (120, 240))
    lengths = []
    for rows in (coarse, fine):
        lengths.append(rows[-1, 1] - rows[len(rows) // 2 - 1, 1])
        assert rows[len(rows) // 2 - 1, 0] == pytest.approx(turn)
    covered = 2.0 * lengths[1] - lengths[0]
    flux = HIGH * gap / (math.sqrt(RT) * turn)
    assert 2.0 * flux / MU < 1600.0
    length, growth = covered * flux * gap / MU, taper * covered
    network = plate(length, 0.01, lambda y: gap * (1.0 + growth * y / length), ny=80)
    result = solve_network_flow(network, NetworkFlowSettings(outlet_pressure=HIGH * stop / turn))
    assert result.mass_flow_kg_s / 0.01 == pytest.approx(flux, rel=5.0e-3)


@pytest.mark.parametrize("outlet", [LOW, 0.5 * HIGH])
def test_turbulent_plates_match_the_averaged_balances_with_heat_from_the_wall(outlet):
    """1D momentum and energy, friction by Churchill, heat by the Colburn analogy.

    In ``Z`` with dZ = f ds / (4 h), ``M = G c / (p h)``, u = M t:
        dP + beta du = -u dZ,   dt + k u du = Pr^(-2/3) (1 - t - k r u^2 / 2) dZ
    """

    k, pr = (GAMMA - 1.0) / GAMMA, MU * 1004.4 / 0.0261
    gap, length, speed = 3.0e-4, 0.03, math.sqrt(RT)

    def rates(m, state, beta):
        t, u = state[0], m * state[0]
        matrix = [
            [beta * m, u],
            [1.0 + k * u * m, -(pr ** (-2 / 3)) * (1.0 - t - k * pr ** (1 / 3) * u * u / 2)],
        ]
        return np.linalg.solve(matrix, [1.0 / m**2 - beta * t, -k * u * t])

    def excess(flux):
        re = 2.0 * flux / MU
        factor = 96.0 / re * friction_ratio(re)
        beta = 1.0 + factor / (8.0 * 0.41**2)
        first = flux * speed / (HIGH * gap)
        sonic = lambda m, s, b: rates(m, s, b)[1]  # noqa: E731
        sonic.terminal = True
        last = flux * speed / (outlet * gap)
        run = solve_ivp(
            rates, (0.02, max(last, 0.03)), [1.0, 0.0], args=(beta,), events=sonic,
            rtol=1e-9, atol=1e-11, dense_output=True,
        )
        if first >= run.t[-1]:
            return -1.0
        return run.y[1, -1] - run.sol(first)[1] - factor * length / (4.0 * gap)

    exact = brentq(excess, 0.05 * HIGH * gap / speed, 0.9 * HIGH * gap / speed, rtol=1e-8)
    assert 2.0 * exact / MU > 8000.0
    result = solve_network_flow(
        plate(length, 0.01, gap, ny=80), NetworkFlowSettings(outlet_pressure=outlet)
    )
    assert result.mass_flow_kg_s / 0.01 == pytest.approx(exact, rel=4.0e-3)


# --------------------------------------------------------------------------- choking
def test_mass_flow_reaches_a_plateau_and_mach_stays_physical():
    network = plate(0.01, 0.01, 2.0e-4, ny=40)
    outlets = [450e3, 400e3, 300e3, 200e3, 101325.0, 50e3, 1e3]
    results = [
        solve_network_flow(network, NetworkFlowSettings(inlet_pressure=HIGH, outlet_pressure=p))
        for p in outlets
    ]
    flows = np.array([r.mass_flow_kg_s for r in results])
    assert all(r.converged for r in results)
    assert np.all(np.diff(flows) >= -1e-9 * flows[-1])
    assert [r.choked for r in results][0] is False
    assert all(r.choked for r in results[-3:])
    assert flows[-3:] == pytest.approx(np.full(3, flows[-1]), rel=1e-9)
    for r in results:
        assert r.max_mach <= r.mach_limit * (1 + 1e-12)
    # and never more than a frictionless isothermal passage at the same static inlet
    assert flows[-1] < 0.01 * 2.0e-4 * HIGH / math.sqrt(RT)


def test_flow_through_an_interior_throat_chokes():
    length = 0.01
    network = plate(length, 0.01, lambda y: 1e-4 * (1.0 + 20.0 * (y / length - 0.5) ** 2), ny=80)
    flows = []
    for outlet in (101325.0, 20e3, 2e3):
        result = solve_network_flow(network, NetworkFlowSettings(outlet_pressure=outlet))
        assert result.converged, result.warnings
        assert result.choked and result.max_mach <= result.mach_limit * (1 + 1e-12)
        assert result.mass_balance_error < 1e-10
        flows.append(result.mass_flow_kg_s)
    assert flows == pytest.approx([flows[0]] * 3, rel=1e-6)
    # no more than a lossless adiabatic nozzle from the total pressure of the inlet
    # (6 x wider): the gas is never colder than without heat from the walls
    exponent = (GAMMA + 1.0) / (2.0 * (GAMMA - 1.0))
    nozzle = math.sqrt(GAMMA / RT) * (2.0 / (GAMMA + 1.0)) ** exponent
    assert flows[0] < 0.01 * 1e-4 * 1.01 * HIGH * nozzle


def test_a_throat_hidden_inside_one_face_is_reported():
    network = plate(0.01, 0.01, lambda y: 1e-4 * (1.0 + 60.0 * abs(y / 0.01 - 0.5)), ny=20)
    result = solve_network_flow(network, NetworkFlowSettings())
    assert any("too coarse for the throat" in text for text in result.warnings)


def test_entrance_loss_lowers_the_flow_by_the_stated_head():
    length, gap, beta, loss = 0.01, 1.0e-4, 1.02, 0.5
    network = plate(length, 0.01, gap, ny=80)
    static = solve_network_flow(network, NetworkFlowSettings(momentum_coefficient=beta))
    option = NetworkFlowSettings(
        momentum_coefficient=beta, inlet_condition="reservoir", entrance_loss=loss
    )
    result = solve_network_flow(network, option)

    def mismatch(flux):
        p = inlet_pressure_of(flux, length, gap, beta, LOW, ratio=friction_ratio)
        speed = flux * RT / (p * gap)
        return p * math.exp(0.5 * (beta + loss) * speed**2 / RT) - HIGH

    flux = static.mass_flow_kg_s / 0.01
    exact = brentq(mismatch, 0.3 * flux, 1.05 * flux, rtol=1e-9)
    assert exact < 0.99 * flux
    assert result.mass_flow_kg_s / 0.01 == pytest.approx(exact, rel=3e-3)


def test_exit_recovery_raises_the_flow():
    network = plate(0.01, 0.01, 1.0e-4, ny=40)
    flows = [
        solve_network_flow(
            network, NetworkFlowSettings(inlet_pressure=1.5e5, exit_loss=k)
        ).mass_flow_kg_s
        for k in (1.0, 0.5, 0.0)
    ]
    assert flows[0] < flows[1] < flows[2]


# ---------------------------------------------------------------------- conservation
@pytest.mark.parametrize("inlet", [111325.0, HIGH])
def test_mass_balance_on_a_rough_crack_with_contact(inlet):
    result = solve_network_flow(rough(), NetworkFlowSettings(inlet_pressure=inlet))
    assert result.converged, result.warnings
    assert result.mass_flow_kg_s > 0.0
    assert abs(result.mass_flow_kg_s - result.mass_flow_out_kg_s) < 1e-10 * result.mass_flow_kg_s
    assert result.mass_balance_error < 1e-10
    assert result.max_mach <= result.mach_limit


# ------------------------------------------------------------------- junctions, holes
def y_network(gaps, n=8, length=0.02, width=0.01):
    """Stem along +x splitting into two inclined branches; one gap per limb."""

    s = np.linspace(0.0, length, n + 1)
    c = 0.5 * math.sqrt(3.0)
    limbs = [
        np.column_stack((s - length, 0 * s, 0 * s)),
        np.column_stack((c * s, 0 * s, 0.5 * s)),
        np.column_stack((c * s, 0 * s, -0.5 * s)),
    ]
    lines = [limbs[0], limbs[1][1:], limbs[2][1:]]
    points = np.vstack(lines)
    count = len(points)
    vertices = np.vstack((points, points + [0.0, width, 0.0]))
    first = np.arange(n + 1)
    chains = [first, np.r_[n, n + 1 + np.arange(n)], np.r_[n, 2 * n + 1 + np.arange(n)]]
    faces, gap = [], []
    for chain, value in zip(chains, gaps):
        for a, b in zip(chain[:-1], chain[1:]):
            faces.append([a, b, b + count, a + count])
            gap.append([value] * 4)
    ends = [[chain[-1], chain[-1] + count] for chain in chains]
    tags = {"inlet": [[0, count]], "outlet": [ends[1], ends[2]]}
    return CrackNetwork(vertices, np.array(faces), np.array(gap), tags).validate()


def test_y_junction_splits_the_flow_by_conductance():
    gaps, length, width = (1.0e-4, 8.0e-5, 5.0e-5), 0.02, 0.01
    result = solve_network_flow(
        y_network(gaps), NetworkFlowSettings(inlet_pressure=LOW + 0.5, outlet_pressure=LOW)
    )
    stem, *branches = [width * g**3 / (24.0 * MU * RT * length) for g in gaps]
    total = 1.0 / (1.0 / stem + 1.0 / sum(branches))
    exact = total * ((LOW + 0.5) ** 2 - LOW**2)
    assert result.mass_flow_kg_s == pytest.approx(exact, rel=1e-5)
    flux = np.linalg.norm(result.face_mass_flux, axis=1) * width
    shares = np.array(branches) / sum(branches) * exact
    assert flux[8:16] == pytest.approx(np.full(8, shares[0]), rel=1e-5)
    assert flux[16:] == pytest.approx(np.full(8, shares[1]), rel=1e-5)


def test_y_junction_at_accident_pressure_conserves_mass():
    result = solve_network_flow(y_network((1.0e-4, 8.0e-5, 5.0e-5)), NetworkFlowSettings())
    assert result.converged and result.mass_balance_error < 1e-10
    assert result.max_mach <= result.mach_limit


@pytest.mark.parametrize("inward", [False, True])
def test_radial_flow_between_a_hole_and_the_rim(inward):
    """Creeping: logarithmic law.  5 bar: radial momentum balance, both directions."""

    r_in, r_out, gap = 0.005, 0.02, 2.2e-5
    vertices, faces, gaps, sides = polar_sheet(r_in, r_out, 40, 24, gap=lambda r: gap + 0 * r)
    tags = {"hole:pipe": sides["inner"], "outlet": sides["outer"]}
    network = CrackNetwork(vertices, faces, gaps, tags).validate()

    def run(high, low, **options):
        inner, outer = (low, high) if inward else (high, low)
        return solve_network_flow(
            network,
            NetworkFlowSettings(outlet_pressure=outer, hole_pressures={"pipe": inner}, **options),
        )

    slow = run(LOW + 0.5, LOW)
    exact = 2 * np.pi * gap**3 * ((LOW + 0.5) ** 2 - LOW**2) / (24 * MU * RT * math.log(r_out / r_in))
    assert abs(slow.hole_mass_flow_kg_s["pipe"]) == pytest.approx(exact, rel=1e-2)
    assert (slow.hole_mass_flow_kg_s["pipe"] < 0) == inward  # positive into the crack
    assert slow.mass_flow_out_kg_s == pytest.approx(slow.hole_mass_flow_kg_s["pipe"], rel=1e-10)

    fast = run(HIGH, LOW, momentum_coefficient=1.2)
    exit_radius = r_in if inward else r_out
    sign = 1.0 if inward else -1.0
    flux = abs(fast.mass_flow_out_kg_s) / (2 * np.pi * exit_radius)
    needed = inlet_pressure_of(
        flux, r_out - r_in, gap, 1.2, LOW, width=lambda s: (exit_radius + sign * s) / exit_radius
    )
    assert needed == pytest.approx(HIGH, rel=5e-3)


def test_curved_flow_builds_the_centripetal_pressure():
    """Annular duct, gap growing with radius: u = K h^2/r and dp/dr = beta rho u^2/r."""

    r_in, r_out, angle = 0.01, 0.02, 1.5 * np.pi
    profile = lambda r: 1.2e-4 * (r / r_in) ** 0.5  # noqa: E731
    nr, nt = 12, 120
    vertices, faces, gaps, sides = polar_sheet(r_in, r_out, nr, nt, angle, profile)
    network = CrackNetwork(vertices, faces, gaps, {"inlet": sides["start"], "outlet": sides["end"]})
    result = solve_network_flow(
        network.validate(), NetworkFlowSettings(inlet_pressure=LOW + 15000.0, outlet_pressure=LOW)
    )
    assert result.converged, result.warnings
    pressure = result.face_pressure_pa.reshape(nr, nt)[:, nt // 2]
    flux = np.linalg.norm(result.face_mass_flux, axis=1).reshape(nr, nt)[:, nt // 2]
    radius = np.linalg.norm(vertices[faces].mean(axis=1), axis=1).reshape(nr, nt)[:, nt // 2]
    density = pressure / RT
    speed = flux / (density * profile(radius))
    force = 1.2 * density * speed**2 / radius
    expected = np.sum(0.5 * (force[1:] + force[:-1]) * np.diff(radius))
    assert expected > 100.0
    assert pressure[-1] - pressure[0] == pytest.approx(expected, rel=0.05)
    # speed profile of the fully developed turn: proportional to h^2 / r = constant here
    assert np.ptp(speed[1:-1]) < 0.05 * speed.mean()


# --------------------------------------------------------------------------- contact
def strip_with_gaps(gaps):
    ny, nx = gaps.shape
    x, y = np.linspace(0.0, 0.01 * (nx - 1), nx), np.linspace(0.0, 0.01 * (ny - 1), ny)
    return from_surface(x, y, -gaps / 2, gaps / 2)


def test_a_contact_line_seals_the_crack():
    gaps = np.full((9, 7), 1.0e-4)
    gaps[4] = 0.0
    result = solve_network_flow(strip_with_gaps(gaps), NetworkFlowSettings())
    assert result.mass_flow_kg_s == 0.0 and result.converged
    assert any("no open path" in text.lower() for text in result.warnings)


def test_contact_touching_only_at_a_corner_does_not_leak():
    gaps = np.full((9, 9), 1.0e-4)
    for i in range(9):  # diagonal staircase of zero-gap nodes from side to side
        gaps[i, i] = 0.0
        if i:
            gaps[i, i - 1] = 0.0
    result = solve_network_flow(strip_with_gaps(gaps), NetworkFlowSettings())
    # inlet (bottom row) and outlet (top row) lie on opposite sides of the staircase
    assert result.mass_flow_kg_s == 0.0


def test_contact_patch_parallel_to_the_flow_removes_its_own_width():
    network = plate(0.02, 0.01, 1.0e-4, ny=10, nx=11)
    gap = network.gap.copy().reshape(10, 10, 4)
    gap[:, 3:6] = 0.0
    patched = CrackNetwork(network.vertices, network.faces, gap.reshape(-1, 4), network.edge_tags)
    settings = NetworkFlowSettings()
    full = solve_network_flow(network, settings)
    rest = solve_network_flow(patched, settings)
    assert rest.mass_flow_kg_s == pytest.approx(0.7 * full.mass_flow_kg_s, rel=1e-6)
    assert np.all(rest.face_mass_flux.reshape(10, 10, 3)[:, 3:6] == 0.0)


# ------------------------------------------------------- against the project's own solver
@pytest.mark.parametrize(("name", "level"), [("input", 2), ("brazilian", 1)])
def test_low_pressure_agrees_with_the_default_lcl_solver(name, level):
    from dem_crack_mesher.flow.lcl_flow import LCLSettings, solve_lcl

    surface = load_example(*EXAMPLES[name])
    pressure = LOW + 10.0
    law = solve_lcl(*surface, LCLSettings(inlet_pressure=str(pressure), refinement=4))
    result = solve_network_flow(
        from_surface(*surface), NetworkFlowSettings(inlet_pressure=pressure, refinement=level)
    )
    assert result.converged, result.warnings
    assert result.mass_flow_kg_s == pytest.approx(law.cases[0].summary["mass_flow_kg_s"], rel=0.01)


# --------------------------------------------------------------------------- refinement
def test_mesh_refinement_order():
    def wavy(n):
        x, y = np.linspace(0.0, 0.02, n + 1), np.linspace(0.0, 0.02, n + 1)
        gx, gy = np.meshgrid(x, y)
        gap = 6e-5 * (1 + 0.4 * np.sin(2 * np.pi * gx / 0.02) * np.sin(2 * np.pi * gy / 0.02 + 0.5))
        return from_surface(x, y, -gap / 2, gap / 2)

    slow = NetworkFlowSettings(inlet_pressure=LOW + 1.0)
    flows = [solve_network_flow(wavy(n), slow).mass_flow_kg_s for n in (10, 20, 40)]
    steps = np.abs(np.diff(flows))
    assert np.log2(steps[-2] / steps[-1]) > 1.85  # second order on the finest pair
    # one set of equations on every mesh: the turning term may be dropped on some only
    fast = NetworkFlowSettings(turning="off")
    flows = [solve_network_flow(wavy(n), fast).mass_flow_kg_s for n in (5, 10, 20)]
    steps = np.abs(np.diff(flows))
    assert steps[-1] < 0.01 * flows[-1]
    assert np.log2(steps[0] / steps[-1]) > 0.9


def test_solver_refinement_equals_a_finer_bilinear_network():
    coarse = plate(0.02, 0.01, lambda y: 5e-5 + 1e-3 * y, ny=8)
    fine = plate(0.02, 0.01, lambda y: 5e-5 + 1e-3 * y, ny=24, nx=7)
    split = solve_network_flow(coarse, NetworkFlowSettings(refinement=3))
    direct = solve_network_flow(fine, NetworkFlowSettings())
    assert split.mass_flow_kg_s == pytest.approx(direct.mass_flow_kg_s, rel=1e-9)
    assert split.face_pressure_pa.shape == (len(coarse.faces),)


def test_triangles_carry_the_same_plate_flow():
    network = plate(0.02, 0.01, 5.0e-5, ny=12)
    a, b, c, d = network.faces.T
    faces = np.vstack((np.column_stack((a, b, c, c)), np.column_stack((a, c, d, d))))
    split = CrackNetwork(
        network.vertices, faces, np.full(faces.shape, 5.0e-5), network.edge_tags
    ).validate()
    for level in (1, 2):
        for over, tolerance in ((1.0, 1e-8), (4.0e5, 3e-3)):  # exact when creeping
            settings = NetworkFlowSettings(inlet_pressure=LOW + over, refinement=level)
            quads = solve_network_flow(network, settings).mass_flow_kg_s
            flow = solve_network_flow(split, settings).mass_flow_kg_s
            assert flow == pytest.approx(quads, rel=tolerance)


def irregular_triangles(length, width, rows, columns, uneven=True):
    """Triangles of uneven shape; returns vertices, faces and the inlet / outlet edges."""

    x, y = np.meshgrid(np.linspace(0, width, columns + 1), np.linspace(0, length, rows + 1))
    shift = uneven * np.random.default_rng(3).uniform(-0.25, 0.25, (2, *x.shape))
    x[:, 1:-1] += shift[0][:, 1:-1] * width / columns
    y[1:-1] += shift[1][1:-1] * length / rows
    number = np.arange(x.size).reshape(x.shape)
    a, b, c, d = (v.ravel() for v in (number[:-1, :-1], number[:-1, 1:], number[1:, 1:], number[1:, :-1]))
    faces = np.vstack((np.column_stack((a, b, c, c)), np.column_stack((a, c, d, d))))
    tags = {
        "inlet": np.column_stack((number[0, :-1], number[0, 1:])),
        "outlet": np.column_stack((number[-1, :-1], number[-1, 1:])),
    }
    return np.column_stack((x.ravel(), y.ravel(), 0.0 * x.ravel())), faces, tags


def test_the_curl_is_exact_for_a_linear_velocity_also_on_walls_and_uneven_triangles():
    vertices, faces, tags = irregular_triangles(0.03, 0.01, 12, 5)
    network = CrackNetwork(vertices, faces, np.full(faces.shape, 1e-4), tags).validate()
    options = NetworkFlowSettings()
    mesh = flow_module._Mesh(network, {"inlet": HIGH, "outlet": LOW}, options)
    gradient = np.array([[1.0, 0.5, 0.0], [0.3, -2.0, 0.0], [0.0, 0.0, 0.0]])
    velocity = vertices[faces[:, :3]].mean(axis=1) @ gradient.T
    up = mesh.normal[:, 2]
    assert (mesh.curl(velocity, 0.0) @ velocity.ravel()) * up == pytest.approx(0.3 - 0.5, abs=1e-9)


@pytest.mark.parametrize("gap", [5.0e-5, 3.0e-4])
@pytest.mark.parametrize(("uneven", "columns"), [(False, 2), (True, 4)])
def test_fast_gas_goes_straight_through_a_plate_of_triangles(gap, uneven, columns):
    vertices, faces, tags = irregular_triangles(0.03, 0.01, 20, columns, uneven)
    network = CrackNetwork(vertices, faces, np.full(faces.shape, gap), tags).validate()
    result = solve_network_flow(network, NetworkFlowSettings())
    exact = solve_network_flow(plate(0.03, 0.01, gap, ny=160), NetworkFlowSettings())
    assert result.converged and result.turning_share == 1.0
    assert result.mass_flow_kg_s == pytest.approx(exact.mass_flow_kg_s, rel=5e-3)


def uneven_patch(seed, spread, size=0.02, cells=8):
    """Square of triangles, every one with a gap of its own (0.1 mm on average)."""

    vertices, faces, tags = irregular_triangles(size, size, cells, cells)
    gap = 1.0e-4 * np.exp(spread * np.random.default_rng(seed).standard_normal(len(faces)))
    return CrackNetwork(vertices, faces, np.repeat(gap[:, None], 4, axis=1), tags).validate()


@pytest.mark.parametrize(("seed", "over"), [(0, 4e5), (1, 4e4), (13, 1e5)])
def test_gap_jumps_in_the_transition_to_turbulence_converge(seed, over):
    settings = NetworkFlowSettings(inlet_pressure=LOW + over, turning="off")
    result = solve_network_flow(uneven_patch(seed, 0.6), settings)
    assert result.max_reynolds > 2000.0
    assert result.converged, result.warnings


def test_turning_only_lowers_the_flow_and_by_the_square_when_it_is_weak():
    """It does no work, so to first order the flow does not notice it."""

    losses, fluxes = [], []
    for over in (250.0, 500.0, 1000.0):
        flows = [
            solve_network_flow(
                uneven_patch(0, 0.3), NetworkFlowSettings(inlet_pressure=LOW + over, turning=turning)
            )
            for turning in ("off", "auto")
        ]
        assert flows[1].turning_share == 1.0
        fluxes.append(flows[0].mass_flow_kg_s)
        losses.append(1.0 - flows[1].mass_flow_kg_s / flows[0].mass_flow_kg_s)
    assert all(loss > 0.0 for loss in losses)
    orders = np.diff(np.log(losses)) / np.diff(np.log(fluxes))
    assert orders == pytest.approx(2.0, abs=0.35)


def test_the_throat_check_ignores_faces_at_rest():
    network = plate(0.02, 0.01, 5.0e-5, ny=8, nx=2)
    options = NetworkFlowSettings(inlet_pressure=LOW + 1e4)
    mesh = flow_module._Mesh(network, {"inlet": LOW + 1e4, "outlet": LOW}, options)
    solver = flow_module._Solver(mesh, options)
    flow_module._follow_path(solver, options)
    solver.state[3][:3] = 0.0
    with np.errstate(all="raise", under="ignore"):
        assert flow_module._coarse_throats(solver) == 0


# ------------------------------------------------------------------------------- folds
def folded_strip(turns, leg, width, gap, rows=6, columns=2, closed_arm=None, flip=False):
    """Flat legs of equal length joined by folds; ``turns`` in degrees, one per fold.

    ``closed_arm`` adds a third sheet with this gap on the first fold.
    """

    angles = np.radians(np.concatenate(([0.0], np.cumsum(turns))))
    line = [np.zeros(2)]
    for angle in angles:
        step = leg / rows * np.array([np.cos(angle), np.sin(angle)])
        line += [line[-1] + step * (k + 1) for k in range(rows)]
    line = np.array(line)
    x = np.linspace(0.0, width, columns + 1)
    vertices = np.array([(a, *point) for point in line for a in x])
    number = np.arange(len(vertices)).reshape(len(line), -1)
    corners = (number[:-1, :-1], number[:-1, 1:], number[1:, 1:], number[1:, :-1])
    faces = np.stack(corners, axis=2).reshape(-1, 4)
    if flip:
        faces[::3] = faces[::3, ::-1]
    gaps = np.full(faces.shape, gap)
    tags = {
        "inlet": np.column_stack((number[0, :-1], number[0, 1:])),
        "outlet": np.column_stack((number[-1, :-1], number[-1, 1:])),
    }
    if closed_arm is not None:
        fold = number[rows]
        extra = vertices[fold] + np.array([0.0, 0.0, -leg])
        new = len(vertices) + np.arange(len(fold))
        vertices = np.vstack((vertices, extra))
        arm = np.column_stack((fold[:-1], fold[1:], new[1:], new[:-1]))
        faces = np.vstack((faces, arm))
        gaps = np.vstack((gaps, np.full(arm.shape, closed_arm)))
    return CrackNetwork(vertices, faces, gaps, tags).validate()


SLOW = {"inlet_pressure": LOW + 300.0, "momentum_coefficient": 1.2}


def slow_flux_through(turns, length, gap, reservoir=False):
    """Friction of the legs plus ``K rho V^2 / 2`` per fold, at a low Mach number."""

    drop = ((LOW + 300.0) ** 2 - LOW**2) / (2.0 * RT)

    def excess(flux):
        re = 2.0 * flux / MU
        friction = 12.0 * MU * flux * length / gap**3 * friction_ratio(re)
        head = sum(float(bend_loss_coefficient(abs(t), flux / MU)) for t in turns)
        head += 1.2 * (reservoir + 2.0 * math.log((LOW + 300.0) / LOW))  # entry, acceleration
        return friction + head * flux**2 / (2.0 * gap**2) - drop

    return brentq(excess, 1e-9, 1.0, rtol=1e-12)


@pytest.mark.parametrize("inlet", ["static", "reservoir"])
@pytest.mark.parametrize("turns", [[30.0], [90.0], [60.0, -60.0, 60.0], [100.0, 45.0, -15.0]])
def test_folds_cost_the_tabulated_share_of_the_dynamic_head(turns, inlet):
    gap, leg = 3.0e-4, 5.0e-3
    length = leg * (len(turns) + 1)
    exact = slow_flux_through(turns, length, gap, inlet == "reservoir")
    assert 100.0 < exact / MU < 500.0
    assert exact < 0.995 * slow_flux_through([], length, gap, inlet == "reservoir")
    settings = NetworkFlowSettings(inlet_condition=inlet, **SLOW)
    for refinement, flip in ((1, False), (2, False), (1, True)):
        network = folded_strip(turns, leg, 0.004, gap, flip=flip)
        result = solve_network_flow(network, replace(settings, refinement=refinement))
        assert result.converged and result.mass_balance_error < 1e-10
        assert result.mass_flow_kg_s / 0.004 == pytest.approx(exact, rel=1e-3)


def test_without_bend_losses_a_folded_strip_is_a_flat_one():
    folded = folded_strip([80.0, -80.0], 5.0e-3, 0.004, 3.0e-4)
    flat = folded_strip([0.0, 0.0], 5.0e-3, 0.004, 3.0e-4)
    without = NetworkFlowSettings(bend_losses=False)
    flow = solve_network_flow(flat, NetworkFlowSettings()).mass_flow_kg_s
    assert solve_network_flow(flat, without).mass_flow_kg_s == flow
    assert solve_network_flow(folded, without).mass_flow_kg_s == pytest.approx(flow, rel=1e-9)
    assert solve_network_flow(folded).mass_flow_kg_s < 0.97 * flow


def test_a_fold_along_the_stream_costs_nothing():
    """Only the flow across the fold turns; the part along it goes straight on."""

    flat = plate(0.02, 0.01, 3.0e-4, ny=8, nx=5)
    vertices = flat.vertices.copy()
    middle = np.sort(np.unique(vertices[:, 0]))[2]
    beyond = vertices[:, 0] > middle
    vertices[beyond, 2] = vertices[beyond, 0] - middle
    vertices[beyond, 0] = middle
    bent = CrackNetwork(vertices, flat.faces, flat.gap, flat.edge_tags).validate()
    flows = [solve_network_flow(n, NetworkFlowSettings()).mass_flow_kg_s for n in (flat, bent)]
    assert flows[1] == pytest.approx(flows[0], rel=1e-9)


def test_a_third_sheet_on_a_fold_takes_the_loss_away_only_when_it_is_open():
    """A junction has no loss in this model; where the third walls touch it is a fold."""

    settings = NetworkFlowSettings(**SLOW)
    flows = [
        solve_network_flow(folded_strip([90.0], 5.0e-3, 0.004, 3.0e-4, closed_arm=arm), settings)
        for arm in (None, 0.0, 3.0e-4)
    ]
    masses = [r.mass_flow_kg_s for r in flows]
    assert masses[1] == pytest.approx(masses[0], rel=1e-12)
    free = solve_network_flow(folded_strip([0.0], 5.0e-3, 0.004, 3.0e-4), settings)
    assert masses[2] == pytest.approx(free.mass_flow_kg_s, rel=1e-6)
    assert any("junction" in text for text in flows[2].warnings)


@pytest.mark.parametrize("over", [300.0, 4.0e5])
def test_an_open_arm_without_exit_stays_at_rest(over):
    strip = folded_strip([90.0], 5.0e-3, 0.004, 3.0e-4)
    armed = folded_strip([90.0], 5.0e-3, 0.004, 3.0e-4, closed_arm=3.0e-4)
    settings = NetworkFlowSettings(inlet_pressure=LOW + over, bend_losses=False)
    with_arm, alone = (solve_network_flow(n, settings) for n in (armed, strip))
    assert with_arm.converged and with_arm.mass_balance_error < 1e-10
    assert with_arm.mass_flow_kg_s == pytest.approx(alone.mass_flow_kg_s, rel=1e-6)


def uneven_folds(rows, columns, heights, gaps, seeds):
    """Patch of triangles with folds everywhere and one gap per face."""

    x, y = np.linspace(0.0, 0.004, columns), np.linspace(0.0, 0.006, rows)
    height = heights * np.random.default_rng(seeds[0]).standard_normal((rows, columns))
    vertices = np.array([(a, b, height[j, i]) for j, b in enumerate(y) for i, a in enumerate(x)])
    number = np.arange(len(vertices)).reshape(rows, columns)
    a, b, c, d = (
        q.ravel() for q in (number[:-1, :-1], number[:-1, 1:], number[1:, 1:], number[1:, :-1])
    )
    faces = np.vstack((np.column_stack((a, b, c, c)), np.column_stack((a, c, d, d))))
    gap = gaps[0] * np.exp(gaps[1] * np.random.default_rng(seeds[1]).standard_normal(len(faces)))
    tags = {
        "inlet": np.column_stack((number[0, :-1], number[0, 1:])),
        "outlet": np.column_stack((number[-1, :-1], number[-1, 1:])),
    }
    return CrackNetwork(vertices, faces, np.repeat(gap[:, None], 4, axis=1), tags).validate()


def test_no_gas_circles_through_an_opening_around_the_end_of_a_fold():
    """Folds that run into the openings, one gap per face."""

    network = uneven_folds(7, 5, 3.0e-4, (3.0e-5, 1.5), (2, 52))
    settings = NetworkFlowSettings(inlet_pressure=LOW + 1.0e4, turning="off")
    result = solve_network_flow(network, settings)
    assert result.converged and result.mass_balance_error < 1e-10


def test_near_sonic_points_in_transition_settle_together():
    """Points at Mach 1 and Re 3000 to 7000 answer each other: one by one they never settle."""

    network = uneven_folds(7, 5, 1.5e-4, (7.0e-5, 0.35), (7, 57))
    settings = NetworkFlowSettings(inlet_pressure=LOW + 2.5e5, turning="off")
    result = solve_network_flow(network, settings)
    assert result.converged and result.mass_balance_error < 1e-10


def test_raw_simulated_crack_converges_with_folds():
    """Sides of 15 um and gaps of 16 um beside 730 um: tangents alone overshoot here."""

    build = pytest.importorskip("dem_crack_mesher.surface.deap_crack_network")
    case = ROOT / "examples/deap/1_simple/results"
    network = build.build_deap_crack_network(case, 10).network
    settings = NetworkFlowSettings(inlet_pressure=LOW + 1.0e5, turning="off")
    results = [
        solve_network_flow(network, replace(settings, bend_losses=on)) for on in (True, False)
    ]
    assert all(r.converged and r.mass_balance_error < 1e-10 for r in results)
    assert 0.90 < results[0].mass_flow_kg_s / results[1].mass_flow_kg_s < 0.99


def test_folds_outside_the_table_are_named():
    fast = solve_network_flow(folded_strip([140.0], 5.0e-3, 0.004, 3.0e-4))
    assert fast.max_reynolds > 2000.0
    assert any("130 degrees" in text for text in fast.warnings)
    assert any("Re_h" in text for text in fast.warnings)
    slow = solve_network_flow(folded_strip([40.0], 5.0e-3, 0.004, 3.0e-4), NetworkFlowSettings(**SLOW))
    assert slow.warnings == []


def test_fast_gas_through_folds_chokes_and_keeps_its_mass():
    network = folded_strip([70.0, -70.0, 70.0], 3.0e-3, 0.004, 2.0e-4, rows=12)
    flows = []
    for outlet in (LOW, 5.0e4, 1.0e4):
        result = solve_network_flow(network, NetworkFlowSettings(outlet_pressure=outlet))
        assert result.converged and result.choked and result.mass_balance_error < 1e-10
        assert result.max_mach <= result.mach_limit * (1.0 + 1e-12)
        flows.append(result.mass_flow_kg_s)
    assert flows == pytest.approx([flows[0]] * 3, rel=1e-9)


# ------------------------------------------------------- raw simulated crack, 1 mm gap
@pytest.fixture(scope="module")
def simple_network():
    from dem_crack_mesher.surface.deap_crack_network import build_deap_crack_network

    return build_deap_crack_network(ROOT / "examples/deap/1_simple/results", 10).network


@pytest.mark.parametrize("over", [100.0, 1.0e4, 4.0e5])
def test_raw_deap_network_with_one_gap_per_face(simple_network, over):
    """1 mm gaps that jump from face to face, junctions and slivers, Re up to 6e4."""

    settings = NetworkFlowSettings(inlet_pressure=LOW + over)
    result = solve_network_flow(simple_network, settings)
    assert result.converged, result.warnings
    assert result.mass_balance_error < 1e-10
    assert result.max_mach <= result.mach_limit * (1 + 1e-12)
    assert 0.0 <= result.turning_share <= 1.0
    # a term that was left out, or only partly kept, is never silent
    silent = not any("turning" in text for text in result.warnings)
    assert silent == (result.turning_share == 1.0)
    # friction and inertia only take flow away from the cubic law
    slow = solve_network_flow(simple_network, NetworkFlowSettings(inlet_pressure=LOW + 1.0))
    scale = ((LOW + over) ** 2 - LOW**2) / ((LOW + 1.0) ** 2 - LOW**2)
    assert 0.0 < result.mass_flow_kg_s < 1.001 * slow.mass_flow_kg_s * scale


def test_reynolds_number_beyond_the_friction_data_is_reported():
    wide = solve_network_flow(plate(1.0, 0.5, 2.0e-2), NetworkFlowSettings(inlet_pressure=2.0e6))
    assert wide.max_reynolds > 1.0e6
    assert any("friction" in text for text in wide.warnings)
    narrow = solve_network_flow(plate(0.05, 0.01, 4.0e-5), NetworkFlowSettings())
    assert narrow.warnings == []


# --------------------------------------------------------------------------- interface
def test_controlled_errors():
    network = plate(0.02, 0.01, 5.0e-5)
    for bad in (
        {"inlet_pressure": 0.0},
        {"outlet_pressure": float("nan")},
        {"refinement": 0},
        {"inlet_condition": "other"},
        {"entrance_loss": -1.0},
        {"entrance_loss": 0.5},  # needs the reservoir condition
        {"exit_loss": 2.0},
        {"momentum_coefficient": 0.5},
        {"hole_pressures": {"missing": 1e5}},
    ):
        with pytest.raises(ValueError, match="network flow"):
            solve_network_flow(network, NetworkFlowSettings(**bad))
    vertices, faces, gaps, sides = polar_sheet(0.005, 0.02, 4, 12)
    hole = CrackNetwork(vertices, faces, gaps, {"hole:a": sides["inner"], "outlet": sides["outer"]})
    with pytest.raises(ValueError, match="hole"):
        solve_network_flow(hole, NetworkFlowSettings())


def test_equal_pressures_give_no_flow():
    result = solve_network_flow(rough(), NetworkFlowSettings(inlet_pressure=LOW))
    assert result.converged and abs(result.mass_flow_kg_s) < 1e-15


def test_reference_integral_against_the_closed_form():
    """The reference itself: constant gap, laminar, closed form of the same balance."""

    length, gap, beta = 0.02, 4.0e-5, 1.2
    flux = reference_flux(length, gap, beta)
    p_exit = max(LOW, flux * math.sqrt(beta * RT) / gap)
    shear = 12.0 * MU * flux * RT / gap**2
    value = quad(lambda p: (gap * p - beta * flux**2 * RT / (gap * p)) / shear, p_exit, HIGH)[0]
    assert value == pytest.approx(length, rel=1e-6)
