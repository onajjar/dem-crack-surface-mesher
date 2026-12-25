"""Choked flow of a gap that varies along the flow only, by marching the thin-gap equations.

Independent of ``crack_gap3d``: symmetric half gap, second-order backward differences along the flow,
one Newton solve for velocity, temperature and pressure of a whole section.  In ``s`` = wall distance
over the gap, ``F = rho u`` and ``V`` the mass flow through a line of constant ``s``:

    d(h F)/dy + dV/ds = 0,                             integral of h F = mass flow per width,
    d(h F u)/dy + d(V u)/ds = -h dp/dy + d(mu/h du/ds)/ds,
    d(h F H)/dy + d(V H)/ds = d(mu/(Pr h) d(cp T)/ds + mu/h d(u^2/2)/ds)/ds,   H = cp T + u^2/2.

A march at a given mass flow has the pressure as an outcome.  Above the choked mass flow a section is
met that cannot pass it: no pressure solves the section any more (its Jacobian becomes singular).
The choked mass flow is found by halving between marches that get past the throat and marches that do
not.  Below it the whole march is subsonic.  Nothing is assumed about the flow after the throat except
that the pressure outside is low enough not to unchoke it; ``critical_outlet`` is the outlet pressure
of the last subsonic march, so any outside pressure below it chokes the throat (whether a shock, a
subsonic or a supersonic flow follows does not matter for the mass flow).
"""

from __future__ import annotations

import numpy as np

MU, R, T, CP, K = 1.831e-5, 287.05, 298.15, 1004.4, 0.0261


def _grid(half_layers, stretching):
    edge = np.linspace(-1.0, 0.0, half_layers + 1)
    return (np.tanh(stretching * edge) / np.tanh(stretching) + 1) / 2


def _cess(edge, reynolds_h):
    """1 + eddy viscosity ratio at the layer edges, blended in between Re = 2300 and 4000."""

    blend = np.clip((2 * reynolds_h - 2300.0) / 1700.0, 0, 1)
    blend = blend**2 * (3 - 2 * blend)
    tau = 0.5 * reynolds_h * np.sqrt(0.0365 * reynolds_h**-0.25)
    a = 2 * edge
    shape = (2 * a - a**2) ** 2 * (3 - 4 * a + 2 * a**2) ** 2 * (1 - np.exp(-a * tau / 25.4)) ** 2
    return 1 + blend * (0.5 * np.sqrt(1 + 0.426**2 * tau**2 / 9 * shape) - 0.5)


def march(y, gap, flux, inlet_pressure, *, turbulent=False, half_layers=30, stretching=1.5):
    """March every mass flow per width in ``flux``; returns passed, pressure and Mach along ``y``."""

    flux = np.atleast_1d(np.asarray(flux, float))
    n, b = half_layers, flux.size
    edge = _grid(n, stretching)
    ds, mid = np.diff(edge), 0.5 * (edge[1:] + edge[:-1])
    # operators from cell values to edges (wall first, symmetry line last)
    mean, slope = np.zeros((n + 1, n)), np.zeros((n + 1, n))
    for i in range(1, n):
        mean[i, i - 1 : i + 1] = 0.5
        slope[i, i - 1 : i + 1] = np.array([-1.0, 1.0]) / (mid[i] - mid[i - 1])
    # second-order one-sided slope at the wall for values that are zero there
    d1, d2 = mid[0], mid[1]
    slope[0, 0], slope[0, 1] = d2 / (d1 * (d2 - d1)), -d1 / (d2 * (d2 - d1))
    split = np.diff(np.eye(n + 1), axis=0)
    gather = np.vstack([np.zeros(n), np.tril(np.ones((n, n))) * ds])
    ratio = np.stack([_cess(edge, f / MU) if turbulent else np.ones(n + 1) for f in flux])
    heat = K / (MU * CP) + (ratio - 1) / 0.9

    # developed profile at the start, as behind a fixed-pressure inlet: a parabola when laminar
    profile = np.stack([np.linalg.solve(-split @ (r[:, None] * slope), ds) for r in ratio])
    profile *= (0.5 / (profile * ds).sum(1))[:, None]
    density = inlet_pressure / (R * T)
    for _ in range(50):  # uniform total temperature at the start
        u = profile * (flux / gap[0])[:, None] / density
        t = T - u**2 / (2 * CP)
        density = (inlet_pressure / (R * t) * profile * ds).sum(1, keepdims=True) * 2
    p = np.full(b, float(inlet_pressure))
    u *= (0.5 * flux / gap[0] / (p[:, None] / (R * t) * u * ds).sum(1))[:, None]

    def carried(u, t, p, h):
        f = h * p[:, None] / (R * t) * u
        return f, f * u, f * (CP * t + 0.5 * u**2), p

    alive = np.ones(b, bool)
    now = carried(u, t, p, gap[0])
    before = now
    old, ps, machs, sign0 = (u, t, p), [p.copy()], [np.zeros(b)], None
    eye = np.eye(n)
    for k in range(1, y.size):
        step, h = y[k] - y[k - 1], gap[k]
        w = step / (y[k - 1] - y[k - 2]) if k > 1 else 0.0
        c0 = (1 + 2 * w) / (1 + w) / step
        c1, c2 = -(1 + w) / step, w**2 / (1 + w) / step
        past = [c1 * a + c2 * z for a, z in zip(now, before)]
        guess = [a + w * (a - z) for a, z in zip((u, t, p), old)]
        old = (u, t, p)
        u, t, p = guess
        done = np.zeros(b, bool)
        for _ in range(12):
            f, fu, fh, _ = carried(u, t, p, h)
            total = CP * t + 0.5 * u**2
            v = -(c0 * f + past[0]) @ gather.T
            um, hm = u @ mean.T, total @ mean.T
            stress = MU / h * ratio * (u @ slope.T)
            warm = MU / h * (heat * CP * ((t - T) @ slope.T) + ratio * (0.5 * u**2 @ slope.T))
            r1 = ds * (c0 * fu + past[1]) + (v * um - stress) @ split.T + h * ds * (c0 * p + past[3])[:, None]
            r2 = ds * (c0 * fh + past[2]) + (v * hm - warm) @ split.T
            r3 = (f * ds).sum(1) - 0.5 * flux
            jac = np.zeros((b, 2 * n + 1, 2 * n + 1))
            fd = {"u": f / u, "t": -f / t, "p": f / p[:, None]}

            def through(df, value):  # change of the flow through the edges, carrying ``value``
                return split @ (value[:, :, None] * (-c0 * gather[None] * df[:, None, :]))

            a, c = slice(0, n), slice(n, 2 * n)
            jac[:, a, a] = (
                eye * (ds * c0 * 2 * f)[:, None, :] + through(fd["u"], um)
                + split @ (v[:, :, None] * mean - MU / h * ratio[:, :, None] * slope)
            )
            jac[:, a, c] = eye * (ds * c0 * fd["t"] * u)[:, None, :] + through(fd["t"], um)
            jac[:, a, -1] = ds * c0 * fd["p"] * u + (-c0 * (fd["p"] @ gather.T) * um) @ split.T + h * ds * c0
            jac[:, c, a] = (
                eye * (ds * c0 * (fd["u"] * total + f * u))[:, None, :] + through(fd["u"], hm)
                + split @ ((v[:, :, None] * mean - MU / h * ratio[:, :, None] * slope) * u[:, None, :])
            )
            jac[:, c, c] = (
                eye * (ds * c0 * (fd["t"] * total + f * CP))[:, None, :] + through(fd["t"], hm)
                + split @ (v[:, :, None] * mean * CP - MU / h * CP * heat[:, :, None] * slope)
            )
            jac[:, c, -1] = ds * c0 * fd["p"] * total + (-c0 * (fd["p"] @ gather.T) * hm) @ split.T
            jac[:, -1, a], jac[:, -1, c] = fd["u"] * ds, fd["t"] * ds
            jac[:, -1, -1] = (fd["p"] * ds).sum(1)
            jac[~alive] = np.eye(2 * n + 1)
            residual = np.concatenate([r1, r2, r3[:, None]], 1)
            residual[~alive] = 0.0
            # scaled so that the determinant neither over- nor underflows
            col = np.r_[np.full(n, 100.0), np.full(n, 300.0), 1e5]
            scaled = jac * col
            row = np.abs(scaled).max(2, keepdims=True)
            change = -col * np.linalg.solve(scaled / row, (residual[:, :, None] / row))[..., 0]
            size = np.abs(change / col).max(1)
            bad = ~np.isfinite(size) | (size > 2.0)
            alive &= ~bad
            change[~alive] = 0.0
            u, t, p = u + change[:, a], t + change[:, c], p + change[:, -1]
            done = size < 1e-9
            if np.all(done | ~alive):
                break
        alive &= done
        sign = np.linalg.slogdet(scaled / row)[0]
        sign0 = sign if sign0 is None else sign0
        alive &= sign == sign0  # a sign change is the other, supersonic, solution
        if not alive.any():
            break
        before, now = now, carried(u, t, p, h)
        rho = p[:, None] / (R * t)
        sound = np.sqrt(CP / (CP - R) * R * np.maximum(t, 1.0))
        machs.append(np.where(alive, (rho * u * ds).sum(1) / (rho * sound * ds).sum(1), np.nan))
        ps.append(np.where(alive, p, np.nan))
    return alive, np.array(ps), np.array(machs)


def choked_flow(y, gap, inlet_pressure, *, rel=1e-5, beyond=None, **options):
    """``(mass flow per width, highest Mach, its place, critical outlet pressure)`` when choked.

    ``beyond``: stop the march there (after the throat), for gaps whose flow separates further on;
    the critical outlet pressure is then the pressure at that place.
    """

    y, gap = np.asarray(y, float), np.asarray(gap, float)
    if beyond is not None:
        keep = y <= beyond * (1 + 1e-12)
        y, gap = y[keep], gap[keep]
    # loss-free nozzle fed at the total pressure of a sonic inlet section: never passed
    high = 1.893 * inlet_pressure * gap.min() * 0.6847 / np.sqrt(R * T)
    low = 0.0
    while high - low > rel * high:
        trial = low + (high - low) * np.arange(1, 12) / 12
        passed, p, mach = march(y, gap, trial, inlet_pressure, **options)
        first = int(np.argmin(passed)) if not passed.all() else trial.size
        if first:
            best = p[:, first - 1], mach[:, first - 1]
            new_low = trial[first - 1]
        else:
            new_low = low
        high = trial[first] if first < trial.size else high
        low = new_low
    p, mach = best
    return low, float(mach.max()), float(y[mach.argmax()]), float(p[-1])
