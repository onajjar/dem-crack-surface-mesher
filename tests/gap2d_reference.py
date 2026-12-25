"""Test helper: direct 2D steady Navier-Stokes solution of a channel with straight-faceted walls.

Taylor-Hood finite elements (biquadratic velocity, bilinear pressure), Newton's method and a sparse
direct solve; nothing here is shared with the solver under test.  Units: flux per width 1, density 1,
kinematic viscosity ``1 / Re_h`` with ``Re_h = flux / viscosity``.
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from scipy.optimize import brentq
from scipy.sparse.linalg import splu

_GP = np.sqrt(0.6) * np.array([-1.0, 0.0, 1.0])
_GW = np.array([5.0, 8.0, 5.0]) / 9.0


def _q(s):
    return np.array([s * (s - 1) / 2, 1 - s * s, s * (s + 1) / 2])


def _dq(s):
    return np.array([s - 0.5, -2 * s, s + 0.5])


def _lin(s):
    return np.array([(1 - s) / 2, (1 + s) / 2])


def _midpoints(a):
    return np.insert(a, np.arange(1, len(a)), (a[1:] + a[:-1]) / 2)


def _geometric(length, first, count):
    ratio = brentq(lambda r: first * (r**count - 1) / (r - 1) - length, 1.0 + 1e-6, 5.0)
    steps = np.concatenate([[0.0], np.cumsum(first * ratio ** np.arange(count))])
    return steps * length / steps[-1]


def element_edges(corners, first=0.06, half_count=11):
    """Element edges along the channel, clustered at every corner."""

    corners = np.asarray(corners, dtype=float)
    pieces = []
    for a, b in zip(corners[:-1], corners[1:]):
        half = _geometric((b - a) / 2, first, half_count)
        pieces += [a + half[:-1], (b - half[::-1])[:-1]]
    return np.concatenate([*pieces, corners[-1:]])


def channel_pressure_drop(corners_y, corners_z, vertical_gap, reynolds_h, *, across=10, half_count=11):
    """Pressure drops of the channel at every ``reynolds_h`` (increasing, used as continuation)."""

    y = element_edges(corners_y, half_count=half_count)
    t = (1 - np.cos(np.linspace(0, np.pi, across + 1))) / 2
    yn, tn = _midpoints(y), _midpoints(t)
    zn = np.interp(yn, corners_y, corners_z)[:, None] + vertical_gap * tn
    yy = np.broadcast_to(yn[:, None], zn.shape)
    nodes = np.arange(zn.size).reshape(zn.shape)
    ny, nt = len(y) - 1, len(t) - 1
    row, col = (m.ravel() for m in np.meshgrid(2 * np.arange(ny), 2 * np.arange(nt), indexing="ij"))
    offset = np.array([(j, k) for j in range(3) for k in range(3)])
    en = nodes[row[:, None] + offset[:, 0], col[:, None] + offset[:, 1]]
    pid = np.arange((ny + 1) * (nt + 1)).reshape(ny + 1, nt + 1)
    offset = np.array([(j, k) for j in range(2) for k in range(2)])
    ep = pid[row[:, None] // 2 + offset[:, 0], col[:, None] // 2 + offset[:, 1]]
    xy = np.stack([yy.ravel()[en], zn.ravel()[en]], -1)
    ne, n, npres = len(en), zn.size, pid.size
    points, stiff, grad = [], np.zeros((ne, 9, 9)), np.zeros((ne, 4, 9, 2))
    for gj, wj in zip(_GP, _GW):
        for gk, wk in zip(_GP, _GW):
            shape = np.outer(_q(gj), _q(gk)).ravel()
            local = np.stack(
                [np.outer(_dq(gj), _q(gk)).ravel(), np.outer(_q(gj), _dq(gk)).ravel()], 1
            )
            jac = np.einsum("ac,eax->ecx", local, xy)
            weight = np.linalg.det(jac) * wj * wk
            assert (weight > 0).all()
            g = np.einsum("ac,exc->eax", local, np.linalg.inv(jac))
            points.append((shape, g, weight))
            stiff += np.einsum("e,eax,ebx->eab", weight, g, g, optimize=True)
            grad -= np.einsum("e,p,eax->epax", weight, np.outer(_lin(gj), _lin(gk)).ravel(), g)
    ri, ci = np.repeat(en, 9, 1).ravel(), np.tile(en, (1, 9)).ravel()

    def assemble(values):
        return sp.csr_matrix((values.ravel(), (ri, ci)), (n, n))

    rp, cp = np.repeat(ep, 9, 1).ravel(), np.tile(en, (1, 4)).ravel()
    b0, b1 = (sp.csr_matrix((grad[..., c].ravel(), (rp, cp)), (npres, n)) for c in range(2))
    laplace = assemble(stiff)
    fixed = np.zeros(zn.shape, bool)
    fixed[:, 0] = fixed[:, -1] = fixed[0] = True
    free = np.flatnonzero(~fixed.ravel())
    nf = len(free)
    slope = np.diff(corners_z) / np.diff(corners_y)
    segment = np.clip(np.searchsorted(corners_y, yn, side="right") - 1, 0, len(slope) - 1)
    profile = np.broadcast_to(6 * tn * (1 - tn) / vertical_gap, zn.shape)
    u, v = profile.ravel().copy(), (profile * slope[segment][:, None]).ravel()
    p = np.zeros(npres)
    key = np.concatenate([yy.ravel()[free], yy.ravel()[free], np.repeat(y, nt + 1) + 1e-9])
    perm = np.argsort(key, kind="stable")
    drops = []
    for reynolds in reynolds_h:
        for _ in range(15):
            conv, reac = np.zeros((ne, 9, 9)), np.zeros((ne, 9, 9, 2, 2))
            velocity = np.stack([u[en], v[en]], -1)
            for shape, g, weight in points:
                ug = np.einsum("a,eax->ex", shape, velocity)
                du = np.einsum("eac,eax->ecx", velocity, g)
                conv += np.einsum("e,a,ebx,ex->eab", weight, shape, g, ug, optimize=True)
                reac += np.einsum("e,a,b,ecx->eabcx", weight, shape, shape, du, optimize=True)
            op = laplace / reynolds + assemble(conv)
            residual = np.concatenate(
                [(op @ u + b0.T @ p)[free], (op @ v + b1.T @ p)[free], b0 @ u + b1 @ v]
            )
            if np.linalg.norm(residual) < 1e-9:
                break
            block = [[assemble(reac[..., i, j]) + (op if i == j else 0 * op) for j in (0, 1)] for i in (0, 1)]
            matrix = sp.bmat(
                [
                    [block[0][0][free][:, free], block[0][1][free][:, free], b0.T.tocsr()[free]],
                    [block[1][0][free][:, free], block[1][1][free][:, free], b1.T.tocsr()[free]],
                    [b0[:, free], b1[:, free], None],
                ],
                "csc",
            )
            step = np.empty(residual.size)
            step[perm] = splu(matrix[perm][:, perm]).solve(-residual[perm])
            u[free] += step[:nf]
            v[free] += step[nf : 2 * nf]
            p += step[2 * nf :]
        else:
            raise RuntimeError(f"2D reference did not converge at Re_h = {reynolds}")
        pressure = p.reshape(pid.shape)
        weights = np.diff(t, prepend=t[0], append=t[-1])
        weights = 0.5 * (weights[1:] + weights[:-1])
        drops.append(float((pressure[0] - pressure[-1]) @ weights))
    return drops
