"""Thin-gap Navier-Stokes flow through one crack sheet, resolved across the gap.

The sheet is given on the project's grids (``x``, ``y``, ``zmin``, ``zmax``).  Its mid-surface is
unfolded facet by facet and the gap ``h`` is measured normal to it.  In the unknowns ``u`` (velocity
tangent to the sheet, on wall-fitted layers) and ``p`` (one pressure across the gap) the steady
Navier-Stokes equations reduce, to leading order in gap/length, to

    rho (u . grad u + w du/dn) = -grad p + d/dn(mu du/dn),      u = 0 on both walls,
    div( integral of rho u over the gap ) = 0,
    rho (u . grad H + w dH/dn) = d/dn( mu/Pr dT cp/dn + mu d(u^2/2)/dn ),   T = wall temperature
                                                                           on both walls,

with ``rho = p / (R T)`` and ``H = cp T + u^2/2``.  No velocity profile is assumed: the parabola is an
outcome, exact on the layers for slow flow.

Choking.  A section passes the most when ``sum of m_k^2 R T_k / (gamma thickness_k) = (p h)^2`` over the
layers ``k`` (no ``gamma`` for gas kept at the wall temperature).  The outlet edge and every edge
between two cells keep that limit.  At a choked edge the pressure downstream has no say in the flow.
Behind a throat inside the crack the flow is taken as subsonic: the pressure jumps at the choked edge
as if a shock stood there, and faster-than-sound pockets behind it are not resolved.  The leak needs
only the throat, so it does not depend on this; the pressures just behind the throat do.  Several edges
in a row may be choked where the gap widens behind the throat.  The error of a choked flow falls in
proportion to the cell size along the flow: a throat needs several cells over its length.

What the thin-gap form leaves out is the turning of the flow at a sharp fold, where the pressure does
vary across the gap.  Folds are the rule on these surfaces (straight facets between data points), so
every cell edge gets a pressure loss ``K(turn, Re_h) rho V^2 / 2``.  ``K`` comes from this project's
own direct 2D Navier-Stokes solutions of a single sharp bend (``_BEND_LOSS``), not from a fit to a
crack; ``bend_losses=False`` removes it.

Validity.  A steady laminar solution is trusted up to a Reynolds number (hydraulic diameter 2h,
``Re = 2 m'/mu``) of about 2300 between smooth plates.  With folds sharper than about 45 degrees it is
doubtful from about 1000: the steady 2D bend solutions behind the table (45 to 130 degrees) stop
converging between 800 and 1500, which is a warning sign and not a computed stability limit.  Above 2300 the solver warns and, unless ``turbulence="off"``, blends in the algebraic eddy
viscosity of Cess (1958), fully active from 4000.  That part is a closure, not a resolved solution.

Method: collocated finite volumes on the unfolded cells, implicit across the gap (one tridiagonal
solve per column), a sparse Newton step for the surface pressure, Anderson acceleration outside.
Pressures are absolute, in pascals; lengths in metres.
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass, field, fields

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import label
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import LinearOperator, gmres, splu

FLOW_DIRECTIONS = ("+y", "-y", "+x", "-x")
REYNOLDS_LAMINAR = 2300.0
REYNOLDS_TURBULENT = 4000.0
REYNOLDS_FOLDS = 1000.0
FOLD_ANGLE = 45.0

# Loss coefficient of one sharp bend between long straight legs of equal normal gap, from direct 2D
# steady Navier-Stokes solutions (Taylor-Hood elements, 16 x 110 elements); the drop of the straight
# legs is subtracted.  Rows: turn in degrees.  Columns: Re_h = m'/mu.  Clamped outside the table.
# Not computed: the 75 degree run did not converge above Re_h = 350, so its last three entries repeat
# the value at 350.  Slightly negative values (a cut corner in slow flow, 90 to 130 degrees at
# Re_h <= 20) are set to 0.
_BEND_RE = np.array([10, 20, 35, 50, 75, 100, 150, 200, 250, 300, 350, 400, 450, 500], float)
_BEND_TURN = np.array([10, 15, 30, 45, 60, 75, 90, 110, 130], float)
_BEND_LOSS = np.array(
    [
        [0.0031, 0.0046, 0.0050, 0.0050, 0.0048, 0.0046, 0.0043, 0.0041, 0.0039, 0.0038, 0.0037, 0.0036, 0.0035, 0.0034],
        [0.0069, 0.0104, 0.0113, 0.0112, 0.0109, 0.0105, 0.0099, 0.0094, 0.0090, 0.0087, 0.0085, 0.0082, 0.0080, 0.0079],
        [0.0255, 0.0411, 0.0456, 0.0461, 0.0455, 0.0445, 0.0428, 0.0416, 0.0407, 0.0401, 0.0396, 0.0393, 0.0390, 0.0388],
        [0.0485, 0.0899, 0.1041, 0.1081, 0.1099, 0.1103, 0.1109, 0.1122, 0.1141, 0.1165, 0.1190, 0.1215, 0.1239, 0.1259],
        [0.0614, 0.1514, 0.1881, 0.2024, 0.2149, 0.2235, 0.2384, 0.2520, 0.2639, 0.2740, 0.2824, 0.2893, 0.2956, 0.3067],
        [0.0372, 0.2143, 0.2959, 0.3343, 0.3741, 0.4036, 0.4488, 0.4811, 0.5045, 0.5221, 0.5356, 0.5356, 0.5356, 0.5356],
        [0.0000, 0.2555, 0.4195, 0.5037, 0.5942, 0.6575, 0.7415, 0.7937, 0.8295, 0.8558, 0.8766, 0.9037, 0.9747, 0.9966],
        [0.0000, 0.1901, 0.5632, 0.7578, 0.9561, 1.0810, 1.2310, 1.3198, 1.3805, 1.4259, 1.4614, 1.5116, 1.5400, 1.5637],
        [0.0000, 0.0000, 0.5124, 0.9161, 1.3011, 1.5324, 1.8066, 1.9719, 2.0904, 2.1860, 2.2699, 2.3477, 2.4223, 2.4941],
    ]
)


def bend_loss_coefficient(turn_degrees, reynolds_h):
    """``K`` in ``dp = K rho V^2 / 2`` for a sharp bend; ``Re_h = m'/mu`` on the gap."""

    turn = np.clip(np.asarray(turn_degrees, float), 0.0, _BEND_TURN[-1])
    log_re = np.log(np.clip(np.asarray(reynolds_h, float), _BEND_RE[0], _BEND_RE[-1]))
    turn, log_re = np.broadcast_arrays(turn, log_re)
    table_re = np.log(_BEND_RE)
    j = np.clip(np.searchsorted(table_re, log_re, side="right") - 1, 0, table_re.size - 2)
    i = np.clip(np.searchsorted(_BEND_TURN, turn, side="right") - 1, 0, _BEND_TURN.size - 2)
    b = (log_re - table_re[j]) / (table_re[j + 1] - table_re[j])
    a = np.clip((turn - _BEND_TURN[i]) / (_BEND_TURN[i + 1] - _BEND_TURN[i]), 0.0, 1.0)
    k = (1 - a) * ((1 - b) * _BEND_LOSS[i, j] + b * _BEND_LOSS[i, j + 1]) + a * (
        (1 - b) * _BEND_LOSS[i + 1, j] + b * _BEND_LOSS[i + 1, j + 1]
    )
    # Below the smallest tabulated turn K follows the power law seen between 10 and 15 degrees.
    return np.where(turn < _BEND_TURN[0], k * (turn / _BEND_TURN[0]) ** 2.1, k)


@dataclass(frozen=True)
class Gap3DSettings:
    """Loads, gas and numerics.  ``refinement`` is (sub-cells in x, sub-cells in y), None = auto."""

    inlet_pressure: float = 501325.0
    outlet_pressure: float = 101325.0
    flow_direction: str = "+y"
    inlet: str = "static"  # "static": fixed pressure at the edge; "reservoir": total pressure
    fluid: str = "ideal_gas"  # or "incompressible" (needs density)
    density: float | None = None
    temperature: float = 298.15  # walls and inlet (total) temperature
    gas_temperature: str = "solve"  # "wall": gas stays at the wall temperature
    dynamic_viscosity: float = 1.831e-5
    gas_constant: float = 287.05
    heat_capacity: float = 1004.4
    thermal_conductivity: float = 0.0261
    bend_losses: bool = True
    turbulence: str = "auto"  # eddy viscosity above Re = 2300; "off": laminar everywhere
    layers: int = 20
    stretching: float = 1.5
    refinement: tuple[int, int] | None = None
    contact_threshold: float = 1.0e-6
    relaxation: float = 0.8
    tolerance: float = 1.0e-5
    max_iterations: int | None = None  # None: 200, or 3 per row of cells if that is more

    def validated(self) -> Gap3DSettings:
        def check(ok: bool, message: str) -> None:
            if not ok:
                raise ValueError(f"crack_gap3d: {message}.")

        for item in fields(self):
            value = getattr(self, item.name)
            if isinstance(item.default, float):
                check(
                    isinstance(value, (int, float, np.number)) and math.isfinite(value) and value >= 0,
                    f"{item.name} must be a finite number >= 0",
                )
        for name in ("outlet_pressure", "temperature", "dynamic_viscosity", "gas_constant",
                     "heat_capacity", "thermal_conductivity", "contact_threshold", "tolerance"):
            check(getattr(self, name) > 0, f"{name} must be > 0")
        check(self.inlet_pressure > self.outlet_pressure, "inlet_pressure must exceed outlet_pressure")
        check(self.flow_direction in FLOW_DIRECTIONS, f"flow_direction must be one of {FLOW_DIRECTIONS}")
        check(self.inlet in ("static", "reservoir"), "inlet must be static or reservoir")
        check(self.fluid in ("ideal_gas", "incompressible"), "fluid must be ideal_gas or incompressible")
        check(self.gas_temperature in ("solve", "wall"), "gas_temperature must be solve or wall")
        check(self.turbulence in ("auto", "off"), "turbulence must be auto or off")
        check(self.heat_capacity > self.gas_constant, "heat_capacity must exceed gas_constant")
        check(
            self.fluid == "ideal_gas" or (self.density is not None and self.density > 0),
            "density must be given for an incompressible fluid",
        )
        check(int(self.layers) == self.layers and self.layers >= 6, "layers must be an integer >= 6")
        if self.max_iterations is not None:
            check(int(self.max_iterations) == self.max_iterations and self.max_iterations >= 1,
                  "max_iterations must be an integer >= 1")
        check(0 < self.relaxation <= 1, "relaxation must be in (0, 1]")
        if self.refinement is not None:
            check(
                len(self.refinement) == 2 and all(int(r) == r and r >= 1 for r in self.refinement),
                "refinement must be two integers >= 1",
            )
        return self


@dataclass(frozen=True)
class Gap3DResult:
    """Flow of one sheet.  Cell arrays are (ny, nx) on ``x_edges`` / ``y_edges``; closed cells NaN."""

    mass_flow_kg_s: float
    mass_flow_out_kg_s: float
    choked: bool  # some of the flow is at the speed of sound, at the outlet or inside the crack
    max_mach: float  # gap-mean speed over the speed of sound, outlet and choked edges included
    max_reynolds: float  # 2 m'/mu
    converged: bool
    iterations: int
    seconds: float
    warnings: list[str]
    x_edges: np.ndarray
    y_edges: np.ndarray
    face_pressure: np.ndarray
    face_mass_flux: np.ndarray  # (ny, nx, 3), kg/s per metre of width, along the sheet
    face_gap: np.ndarray
    outlet_pressure: np.ndarray  # along the outlet edge; above the outside pressure where choked
    choked_fraction: float
    max_turn_degrees: float
    max_cell_imbalance: float  # largest net mass flow of a cell over the total flow
    layer_edges: np.ndarray  # 0 (zmin wall) to 1 (zmax wall)
    layer_velocity: np.ndarray  # (layers, ny, nx, 3), m/s
    layer_temperature: np.ndarray  # (layers, ny, nx), K
    history: np.ndarray = field(repr=False)
    choked_inside: float = 0.0  # share of the leak that passes choked throats inside the crack
    choked_share: float = 0.0  # the same with the choked part of the outlet; 1: the outlet pressure
    # has no influence on the leak


# --------------------------------------------------------------------------- geometry
def _axis(values: np.ndarray, axis: int, name: str) -> np.ndarray:
    array = np.asarray(values, float)
    if array.ndim == 2:
        line = array[0] if axis == 0 else array[:, 0]
        same = line[None, :] if axis == 0 else line[:, None]
        if not np.allclose(array, same, rtol=1e-10, atol=1e-9 * max(np.ptp(line), 1e-300)):
            raise ValueError(f"crack_gap3d: the {name} grid is not rectilinear.")
        array = line
    if array.ndim != 1 or array.size < 2 or not np.isfinite(array).all():
        raise ValueError(f"crack_gap3d: {name} must hold at least 2 finite values.")
    steps = np.diff(array)
    if not (np.all(steps > 0) or np.all(steps < 0)):
        raise ValueError(f"crack_gap3d: {name} must be strictly monotonic.")
    return array


def _subdivide(axis: np.ndarray, count: int) -> np.ndarray:
    inner = axis[:-1, None] + np.diff(axis)[:, None] * np.arange(count) / count
    return np.append(inner.ravel(), axis[-1])


def _norm(v: np.ndarray, axis: int = 0) -> np.ndarray:
    return np.sqrt((v**2).sum(axis))


class _Sheet:
    """Unfolded cells, flow from row 0 to the last row.  Vectors are pairs in each cell's own plane."""

    def __init__(self, x, y, zmin, zmax, threshold):
        gap = np.clip(zmax - zmin, 0.0, None)
        gx, gy = np.meshgrid(x, y)
        p = np.stack([gx, gy, zmin + gap / 2], -1)
        c = 0.25 * (p[:-1, :-1] + p[1:, :-1] + p[:-1, 1:] + p[1:, 1:])
        mid = {
            "S": 0.5 * (p[:-1, :-1] + p[:-1, 1:]), "N": 0.5 * (p[1:, :-1] + p[1:, 1:]),
            "W": 0.5 * (p[:-1, :-1] + p[1:, :-1]), "E": 0.5 * (p[:-1, 1:] + p[1:, 1:]),
        }
        along, side = mid["N"] - mid["S"], mid["E"] - mid["W"]
        normal = np.cross(side, along)
        self.area = _norm(normal, -1)
        self.normal = normal = normal / self.area[..., None]
        self.t1 = along / _norm(along, -1)[..., None]
        self.t2 = np.cross(self.t1, normal)

        def local(v):
            return np.stack([(v * self.t1).sum(-1), (v * self.t2).sum(-1)])

        self.shape = self.area.shape
        self.gap = 0.25 * (gap[:-1, :-1] + gap[1:, :-1] + gap[:-1, 1:] + gap[1:, 1:]) * normal[..., 2]
        shut = gap < threshold
        self.open = ~(shut[:-1, :-1] | shut[1:, :-1] | shut[:-1, 1:] | shut[1:, 1:])
        self.along, self.side = local(along), local(side)
        edge = {
            "S": p[:-1, 1:] - p[:-1, :-1], "N": p[1:, 1:] - p[1:, :-1],
            "W": p[1:, :-1] - p[:-1, :-1], "E": p[1:, 1:] - p[:-1, 1:],
        }
        # Per cell side: edge length, unit normal (towards +row / +column), unit tangent, and the
        # normal and tangential distances between cell centre and edge middle.
        self.length, self.nu, self.tan, self.dn, self.dt = {}, {}, {}, {}, {}
        for s in "SNWE":
            e = local(edge[s])
            self.length[s] = _norm(e)
            self.tan[s] = e = e / self.length[s]
            self.nu[s] = np.stack([e[1], -e[0]] if s in "SN" else [-e[1], e[0]])
            d = local(c - mid[s]) if s in "SW" else local(mid[s] - c)
            self.dn[s], self.dt[s] = (d * self.nu[s]).sum(0), (d * e).sum(0)

        def turn(a, b):
            return np.degrees(np.arccos(np.clip((a * b).sum(-1), -1.0, 1.0)))

        self.turn_row = turn(normal[1:], normal[:-1])
        self.turn_col = turn(normal[:, 1:], normal[:, :-1])


def _layers(count: int, stretching: float):
    """Layer edges, thicknesses and wall-normal conductances for which a parabola is exact."""

    s = np.linspace(-1.0, 1.0, count + 1)
    if stretching > 0:
        s = np.tanh(stretching * s) / math.tanh(stretching)
    edges = (s + 1) / 2
    size = np.diff(edges)
    mean = np.diff(3 * edges**2 - 2 * edges**3) / size  # layer means of 6 s (1 - s)
    spacing = np.diff(0.5 * (edges[1:] + edges[:-1]))
    stress, plain = 6 * (1 - 2 * edges[1:-1]), np.diff(mean) / spacing
    factor = np.ones(count - 1)
    usable = np.abs(stress) > 1e-9
    factor[usable] = stress[usable] / plain[usable]
    return edges, size, np.concatenate([[6 / mean[0]], factor / spacing, [6 / mean[-1]]]), 1 / spacing


def _tridiagonal(lower, diagonal, upper, right):
    """Solve in place for several right-hand sides along axis 0, for all columns at once."""

    count = diagonal.shape[0]
    factor = np.empty_like(diagonal)
    inverse = 1.0 / diagonal[0]
    factor[0] = upper[0] * inverse
    for r in right:
        r[0] *= inverse
    for k in range(1, count):
        inverse = 1.0 / (diagonal[k] - lower[k] * factor[k - 1])
        factor[k] = upper[k] * inverse
        for r in right:
            r[k] = (r[k] - lower[k] * r[k - 1]) * inverse
    for k in range(count - 2, -1, -1):
        for r in right:
            r[k] -= factor[k] * r[k + 1]
    return right


def _scaled(matrix: csr_matrix, rows: np.ndarray) -> csr_matrix:
    data = matrix.data * np.repeat(rows, np.diff(matrix.indptr))
    return csr_matrix((data, matrix.indices, matrix.indptr), matrix.shape)


def _contraction(upstream, downstream):
    """Momentum carried into a narrower cell, chosen so that a narrowing alone loses no energy."""

    ratio = upstream / downstream
    return np.where(ratio > 1.0, 0.5 * (ratio + 1.0 / ratio), 1.0)


# --------------------------------------------------------------------------- solver
class _Solver:
    """Fields: ``u`` (2, layers, rows, cols), ``p``, ``h_ex`` = H - cp Tw and layer mass flows."""

    def __init__(self, sheet: _Sheet, active: np.ndarray, settings: Gap3DSettings):
        self.g, self.s, self.open = sheet, settings, active
        rows, cols = self.shape = sheet.shape
        self.edges, self.ds, self.conductance, self.inverse_spacing = _layers(
            int(settings.layers), settings.stretching
        )
        self.h = np.where(active, sheet.gap, 1.0)
        self.gas = settings.fluid == "ideal_gas"
        self.thermal = self.gas and settings.gas_temperature == "solve"
        self.mu, self.cp = settings.dynamic_viscosity, settings.heat_capacity
        self.r_gas = settings.gas_constant
        self.gamma = self.cp / (self.cp - self.r_gas)
        self.prandtl = self.mu * self.cp / settings.thermal_conductivity
        self.row_open = np.zeros((rows + 1, cols), bool)
        self.row_open[1:-1] = active[1:] & active[:-1]
        self.row_open[0], self.row_open[-1] = active[0], active[-1]
        self.col_open = np.zeros((rows, cols + 1), bool)
        self.col_open[:, 1:-1] = active[:, 1:] & active[:, :-1]
        self._operators()
        k = int(settings.layers)
        self.u = np.zeros((2, k, rows, cols))
        self.h_ex = np.zeros((k, rows, cols))
        self.m_row, self.m_col = np.zeros((k, rows + 1, cols)), np.zeros((k, rows, cols + 1))
        # The outlet pressure is lowered in steps from half the inlet pressure, so that the first
        # iterations, which do not know yet whether the flow chokes, stay subsonic.
        pin = settings.inlet_pressure
        pout = self.outside = max(settings.outlet_pressure, 0.5 * pin if self.gas else 0.0)
        position = (np.arange(rows)[:, None] + 0.5) / rows * np.ones(cols)
        self.p = (
            np.sqrt(pin**2 + (pout**2 - pin**2) * position) if self.gas
            else pin + (pout - pin) * position
        )
        self.p_in, self.u_in = np.full(cols, pin), np.zeros(cols)
        self.p_out, self.choked = np.full(cols, pout), np.zeros(cols, bool)
        self.lu = None
        # The momentum a cell receives is that of the last iteration, so it travels one row per step.
        self.limit = int(settings.max_iterations or max(200, 3 * rows))

    # ---- constant sparse operators
    def _operators(self) -> None:
        g, (rows, cols) = self.g, self.shape
        cell = np.arange(rows * cols).reshape(rows, cols)

        def difference(shape, left, right, has_left, has_right):
            number = np.arange(shape[0] * shape[1]).reshape(shape)
            r = np.concatenate([number[has_left], number[has_right]])
            c = np.concatenate([left[has_left], right[has_right]])
            v = np.concatenate([-np.ones(has_left.sum()), np.ones(has_right.sum())])
            return csr_matrix((v, (r, c)), (number.size, cell.size))

        self.ops = []
        for axis in (0, 1):
            shape = (rows + 1, cols) if axis == 0 else (rows, cols + 1)
            usable = self.row_open if axis == 0 else self.col_open
            low, high = ("N", "S") if axis == 0 else ("E", "W")
            inner_low = (slice(1, None), slice(None)) if axis == 0 else (slice(None), slice(1, None))
            inner_high = (slice(-1), slice(None)) if axis == 0 else (slice(None), slice(-1))
            left, right = np.zeros(shape, int), np.zeros(shape, int)
            left[inner_low], right[inner_high] = cell, cell
            has_left, has_right = np.zeros(shape, bool), np.zeros(shape, bool)
            has_left[inner_low], has_right[inner_high] = True, True
            has_left, has_right = has_left & usable, has_right & usable
            none = np.zeros(shape, bool)
            offset = np.zeros(shape)
            offset[inner_low] += g.dt[low]
            offset[inner_high] += g.dt[high]
            tangential = self._tangential(axis, shape, cell)
            step = difference(shape, left, right, has_left, has_right)
            here, there = np.zeros(shape), np.zeros(shape)
            here[inner_low], there[inner_high] = g.dt[low], g.dt[high]
            self.ops.append(
                {
                    "step": step,
                    "left": -difference(shape, left, right, has_left, none),
                    "right": difference(shape, left, right, none, has_right),
                    "tangential": tangential,
                    "drive": (_scaled(tangential, offset.ravel()) - step).tocsr(),
                    # pressure at the edge as each neighbour extrapolates it, without friction
                    "from_low": _scaled(tangential, here.ravel())
                    - difference(shape, left, right, has_left, none),
                    "from_high": difference(shape, left, right, none, has_right)
                    - _scaled(tangential, there.ravel()),
                    "out": (-step.T).tocsr(),
                    "low": low, "high": high, "at_low": inner_low, "at_high": inner_high,
                    "open": usable, "shape": shape,
                }
            )
        determinant = g.along[0] * g.side[1] - g.along[1] * g.side[0]
        self.gradient = (
            g.side[1] / determinant, -g.along[1] / determinant,
            -g.side[0] / determinant, g.along[0] / determinant,
        )
        self.wall_cells = diags((~self.open).ravel().astype(float), format="csr")

    def _tangential(self, axis, shape, cell):
        """Pressure gradient along each edge: mean of the open neighbour differences beside it."""

        rows, cols = self.shape
        pitch = _norm(self.g.side if axis == 0 else self.g.along)
        j, i = np.indices(shape)
        count, entries = np.zeros(shape), []
        for across in (-1, 0):
            for along in (-1, 0):
                if axis == 0:
                    a, b = (j + across, i + along), (j + across, i + along + 1)
                else:
                    a, b = (j + along, i + across), (j + along + 1, i + across)
                inside = (a[0] >= 0) & (b[0] < rows) & (a[1] >= 0) & (b[1] < cols)
                a = tuple(np.where(inside, v, 0) for v in a)
                b = tuple(np.where(inside, v, 0) for v in b)
                inside &= self.open[a] & self.open[b]
                count += inside
                entries.append((cell[a], cell[b], inside / (0.5 * (pitch[a] + pitch[b]))))
        number = np.arange(j.size)
        r, c, v = [], [], []
        for a, b, weight in entries:
            weight = (weight / np.maximum(count, 1)).ravel()
            r += [number, number]
            c += [a.ravel(), b.ravel()]
            v += [-weight, weight]
        matrix = csr_matrix(
            (np.concatenate(v), (np.concatenate(r), np.concatenate(c))), (j.size, cell.size)
        )
        matrix.eliminate_zeros()
        return matrix

    # ---- local closures
    def temperature(self) -> np.ndarray:
        if not self.thermal:
            return np.broadcast_to(self.s.temperature, self.h_ex.shape)
        t = self.s.temperature + (self.h_ex - 0.5 * (self.u**2).sum(0)) / self.cp
        return np.clip(t, 0.3 * self.s.temperature, 3.0 * self.s.temperature)

    def density(self) -> np.ndarray:
        if not self.gas:
            return np.full(self.h_ex.shape, float(self.s.density))
        return self.p / (self.r_gas * self.temperature())

    def mass_flux(self) -> np.ndarray:
        """Mass flow per width of every cell in its own plane."""

        return (self.density() * self.u * self.ds[:, None, None]).sum(1) * self.h

    def viscosity_ratio(self):
        """1 + eddy viscosity ratio at the layer edges (Cess), or None while laminar."""

        if self.s.turbulence == "off":
            return None
        reynolds = 2 * _norm(self.mass_flux()) / self.mu
        blend = np.clip((reynolds - REYNOLDS_LAMINAR) / (REYNOLDS_TURBULENT - REYNOLDS_LAMINAR), 0, 1)
        blend = blend**2 * (3 - 2 * blend) * self.open
        if not blend.any():
            return None
        re_h = np.maximum(reynolds / 2, 1.0)
        re_tau = 0.5 * re_h * np.sqrt(0.073 / 2 * re_h**-0.25)  # friction Reynolds number, Dean (1978)
        wall = 2 * np.minimum(self.edges, 1 - self.edges)[:, None, None]  # 0 wall, 1 middle
        shape = (2 * wall - wall**2) ** 2 * (3 - 4 * wall + 2 * wall**2) ** 2
        damping = (1 - np.exp(-wall * re_tau / 25.4)) ** 2
        eddy = 0.5 * np.sqrt(1 + 0.426**2 * re_tau**2 / 9 * shape * damping) - 0.5
        return 1 + blend * eddy

    def bend_drag(self):
        """Bend losses as a linear drag on the two cells of each edge, along the edge normal."""

        drag, tensor = np.zeros(self.shape), np.zeros((3, *self.shape))
        if not self.s.bend_losses:
            return drag, tensor
        g = self.g
        for op, flow, turn, low, high in (
            (self.ops[0], self.m_row.sum(0)[1:-1], g.turn_row, np.s_[:-1, :], np.s_[1:, :]),
            (self.ops[1], self.m_col.sum(0)[:, 1:-1], g.turn_col, np.s_[:, :-1], np.s_[:, 1:]),
        ):
            inner = op["open"][1:-1] if op is self.ops[0] else op["open"][:, 1:-1]
            length = 0.5 * (g.length[op["low"]][low] + g.length[op["high"]][high])
            flux = np.abs(flow) / length
            loss = 0.25 * bend_loss_coefficient(turn, flux / self.mu) * inner * flux * length
            for where, side in ((low, op["low"]), (high, op["high"])):
                n = g.nu[side][(slice(None), *where)]
                drag[where] += loss
                tensor[(0, *where)] += loss * n[0] ** 2
                tensor[(1, *where)] += loss * n[0] * n[1]
                tensor[(2, *where)] += loss * n[1] ** 2
        return drag, tensor

    # ---- one outer iteration
    def _upwind(self):
        """Inflow per layer and the momentum and enthalpy it brings (turned at the edge)."""

        g, u, h = self.g, self.u, self.h
        mr, mc = self.m_row, self.m_col
        arriving = np.zeros(self.h_ex.shape)
        momentum, enthalpy = np.zeros_like(u), np.zeros_like(arriving)
        up, down = slice(1, None), slice(None, -1)
        for inflow, target, source, there, here in (
            (np.maximum(mr[:, 1:-1], 0), (up, slice(None)), (down, slice(None)), "N", "S"),
            (np.maximum(-mr[:, 1:-1], 0), (down, slice(None)), (up, slice(None)), "S", "N"),
            (np.maximum(mc[:, :, 1:-1], 0), (slice(None), up), (slice(None), down), "E", "W"),
            (np.maximum(-mc[:, :, 1:-1], 0), (slice(None), down), (slice(None), up), "W", "E"),
        ):
            a, b = (slice(None), *source), (slice(None), *target)
            n0, e0 = g.nu[there][a], g.tan[there][a]
            n1, e1 = g.nu[here][b], g.tan[here][b]
            first, second = u[(0, *a)], u[(1, *a)]
            factor = _contraction(h[source], h[target])
            across = (first * n0[0] + second * n0[1]) * factor * inflow
            along = (first * e0[0] + second * e0[1]) * inflow
            momentum[(0, *b)] += across * n1[0] + along * e1[0]
            momentum[(1, *b)] += across * n1[1] + along * e1[1]
            arriving[b] += inflow
            if self.thermal:
                enthalpy[b] += inflow * self.h_ex[a]
        return arriving, momentum, enthalpy

    def step(self) -> None:
        g, s, h, area = self.g, self.s, self.h, self.g.area
        rows, cols = self.shape
        ds = self.ds[:, None, None]
        rho = self.density()
        arriving, momentum, enthalpy = self._upwind()
        entry = np.zeros_like(arriving)
        entry[:, 0] = np.maximum(self.m_row[:, 0], 0)
        if s.inlet == "reservoir":
            momentum[:, :, 0] += entry[:, 0] * self.u_in * g.nu["S"][:, None, 0]
        momentum_in = arriving + entry if s.inlet == "reservoir" else arriving

        # Flow through the layer edges from each layer's own mass balance.
        net = np.diff(self.m_row, axis=1) + np.diff(self.m_col, axis=2)
        through = -np.cumsum(net - net.sum(0) * ds, 0)[:-1]
        viscous = self.mu * area / h * self.conductance[:, None, None]
        ratio = self.viscosity_ratio()
        thermal_ratio = 1 / self.prandtl if ratio is None else 1 / self.prandtl + (ratio - 1) / 0.9
        molecular = viscous
        if ratio is not None:
            viscous = viscous * ratio

        def columns(exchange, inflow):
            mixing = np.maximum(exchange[1:-1], np.abs(through) / 2)
            lower, upper = np.zeros_like(rho), np.zeros_like(rho)
            upper[:-1] = through / 2 - mixing
            lower[1:] = -through / 2 - mixing
            diagonal = inflow - upper - lower
            diagonal[0] += exchange[0]
            diagonal[-1] += exchange[-1]
            return lower, diagonal, upper

        lower, diagonal, upper = columns(viscous, momentum_in)
        drag, tensor = self.bend_drag()
        diagonal += drag * ds
        momentum[0] += ds * ((drag - tensor[0]) * self.u[0] - tensor[1] * self.u[1])
        momentum[1] += ds * ((drag - tensor[2]) * self.u[1] - tensor[1] * self.u[0])
        right = [
            np.where(self.open, momentum[0], 0.0),
            np.where(self.open, momentum[1], 0.0),
            np.where(self.open, h * area * ds, 0.0),
        ]
        u0, u1, response = _tridiagonal(lower, diagonal, upper, right)

        # Mass flow of each side without pressure gradient, and resistance centre-to-edge.
        weight = rho * h * ds
        gain = weight * response
        total_gain = np.where(self.open, gain.sum(0), 1.0)
        free, free_sum, resist = {}, {}, {}
        for side in "SNWE":
            n, length = g.nu[side], g.length[side]
            free[side] = weight * (u0 * n[0] + u1 * n[1]) * length
            free_sum[side] = free[side].sum(0)
            resist[side] = g.dn[side] / (total_gain * length)

        flow, change = self._pressure(free_sum, resist)
        new_p = self.p + change
        scale = new_p / self.p if self.gas else 1.0
        share = gain / total_gain
        jump, layer = {}, {}
        for side, q in (("N", flow[0][1:]), ("S", flow[0][:-1]), ("E", flow[1][:, 1:]), ("W", flow[1][:, :-1])):
            lack = free_sum[side] * scale - q
            jump[side] = resist[side] / scale * lack
            layer[side] = free[side] * scale - share * lack
        slope_row = (self.ops[0]["tangential"] @ new_p.ravel()).reshape(rows + 1, cols)
        slope_col = (self.ops[1]["tangential"] @ new_p.ravel()).reshape(rows, cols + 1)
        d_row = jump["N"] + jump["S"] + slope_row[1:] * g.dt["N"] + slope_row[:-1] * g.dt["S"]
        d_col = jump["E"] + jump["W"] + slope_col[:, 1:] * g.dt["E"] + slope_col[:, :-1] * g.dt["W"]
        a, b, c, d = self.gradient
        old_u = self.u
        self.u = np.where(
            self.open,
            np.stack([u0 - response * (a * d_row + b * d_col), u1 - response * (c * d_row + d * d_col)]),
            0.0,
        )
        m_row, m_col = np.zeros_like(self.m_row), np.zeros_like(self.m_col)
        m_row[:, 0], m_row[:, -1] = layer["S"][:, 0], layer["N"][:, -1]
        m_row[:, 1:-1] = 0.5 * (layer["N"][:, :-1] + layer["S"][:, 1:])
        m_col[:, :, 1:-1] = 0.5 * (layer["E"][:, :, :-1] + layer["W"][:, :, 1:])
        self.m_row, self.m_col = np.where(self.row_open, m_row, 0), np.where(self.col_open, m_col, 0)

        if self.thermal:
            # Total enthalpy above the wall value; it arrives at the wall value from outside.
            kinetic = 0.5 * (self.u**2).sum(0)
            lower, diagonal, upper = columns(molecular * thermal_ratio, arriving + entry)
            plain = self.mu * area / h * self.inverse_spacing[:, None, None]
            unlike = 1 - 1 / self.prandtl
            if ratio is not None:
                unlike = unlike + (ratio[1:-1] - 1) * (1 - 1 / 0.9)
            work = plain * unlike * np.diff(kinetic, axis=0)
            source = enthalpy
            source[:-1] += work
            source[1:] -= work
            self.h_ex = np.where(self.open, _tridiagonal(lower, diagonal, upper, [source])[0], 0.0)

        self.change_u = np.abs(self.u - old_u).max() / max(np.abs(self.u).max(), 1e-300)
        self.change_p = np.abs(change).max() / s.inlet_pressure
        self.p = new_p
        self.flow_in, self.flow_out = flow[0][0].sum(), flow[0][-1].sum()
        if s.inlet == "reservoir":
            self._reservoir(flow[0][0])

    def _reservoir(self, flow) -> None:
        """Loss-free, uniform entry from rest: static edge pressure from the total pressure."""

        s, flux = self.s, np.maximum(flow, 0) / (self.h[0] * self.g.length["S"][0])
        if self.gas:
            ratio = self.p_in / s.inlet_pressure
            t = s.temperature * (ratio ** ((self.gamma - 1) / self.gamma) if self.thermal else 1.0)
            self.u_in = flux * self.r_gas * t / self.p_in
            if self.thermal:
                base = np.maximum(1 - self.u_in**2 / (2 * self.cp * s.temperature), 0.2)
                target = s.inlet_pressure * base ** (self.gamma / (self.gamma - 1))
            else:
                target = s.inlet_pressure * np.exp(-self.u_in**2 / (2 * self.r_gas * s.temperature))
        else:
            self.u_in = flux / s.density
            target = s.inlet_pressure - 0.5 * s.density * self.u_in**2
        self.p_in = 0.5 * (self.p_in + target)

    def _limit(self, layers, t, p, area, widens=False):
        """Most flow a section passes, from the layer flows, temperature and pressure upstream of it.

        Momentum balance of a short piece at the section: the flow is critical when
        ``p h = sqrt(sum of m_k^2 R T_k / thickness_k)``, divided by ``sqrt(gamma)`` when the gas
        cools as it accelerates.  Friction speeds the gas up, so away from the outlet it can be at the
        speed of sound only where its way ``widens``.  There the section is a throat, and the gas still
        speeds up and cools from the middle of the cell to it; without this the throat would choke too
        late, by an amount that falls only in proportion to the cell size.  Returns the pressure the
        cell must offer per unit of flow (critical pressure plus that momentum) and the Mach number at
        the section.
        """

        flux = np.abs(layers.sum(0))
        ds = self.ds[:, None, None] if layers.ndim == 3 else self.ds[:, None]
        u = np.abs(layers) * self.r_gas * t / (ds * p * area)
        t_edge = t
        for _ in range(4):
            moment = (layers**2 * t_edge / ds).sum(0) * self.r_gas
            critical = np.sqrt(moment / (self.gamma if self.thermal else 1.0)) / area
            # guards for the first iterations: no slowing down, no more than half the temperature lost
            ratio = np.maximum(p / np.maximum(critical, 1e-100), 1.0)
            if self.thermal:
                faster = ratio * t_edge / t
                colder = np.maximum(t - 0.5 * u**2 * (faster**2 - 1) / self.cp, 0.5 * t)
                t_edge = np.where(widens, colder, t)
        gained = widens * np.abs((np.abs(layers) * u * (ratio * t_edge / t - 1)).sum(0)) / area
        mass = ds / t_edge
        speed = flux * self.r_gas / (np.maximum(critical, 1e-100) * area * mass.sum(0))
        sound = (mass * np.sqrt(self.gamma * self.r_gas * t_edge)).sum(0) / mass.sum(0)
        return (critical + gained) / np.maximum(flux, 1e-100), speed / sound

    def _throats(self, axis, op, free, resist):
        """Edges inside the crack that pass all the flow they can, i.e. that are choked.

        An edge is choked when its limit is below the flow that the pressures on its two sides would
        drive.  Returns the direction of the choked flow (0: not choked) and the pressure per flow
        that then replaces the pressure downstream.
        """

        low, high = op["low"], op["high"]
        layers = self.m_row if axis == 0 else self.m_col
        total = layers.sum(0)
        back = total < 0
        inner = op["open"] & (total != 0)
        if axis == 0:
            inner[0] = inner[-1] = False
        else:
            inner[:, 0] = inner[:, -1] = False

        def upstream(at_low, at_high):
            lead = (slice(None),) * (at_low.ndim - 2)
            out, other = (np.ones((*at_low.shape[:-2], *op["shape"])) for _ in range(2))
            out[(*lead, *op["at_low"])] = at_low
            other[(*lead, *op["at_high"])] = at_high
            return np.where(back, other, out)

        def side(values, place):
            out = np.ones(op["shape"])
            out[place] = values
            return out

        t, p, h = (upstream(a, a) for a in (self.temperature(), self.p, self.h))
        area = h * upstream(self.g.length[low], self.g.length[high])
        # more than rounding: between parallel plates the section that chokes is the outlet
        widens = np.where(back, side(self.h, op["at_low"]), side(self.h, op["at_high"])) > h * (1 + 1e-9)
        needed, mach = self._limit(layers, t, p, area, widens)
        current = self.p.ravel()
        r_low, f_low, r_high, f_high = (np.zeros(op["shape"]) for _ in range(4))
        r_low[op["at_low"]], f_low[op["at_low"]] = resist[low], free[low]
        r_high[op["at_high"]], f_high[op["at_high"]] = resist[high], free[high]
        from_low = (op["from_low"] @ current).reshape(op["shape"]) + r_low * f_low
        from_high = (op["from_high"] @ current).reshape(op["shape"]) - r_high * f_high
        through = (from_low - from_high) / np.where(inner, r_low + r_high, 1.0)
        limit = np.where(back, from_high / (r_high + needed), from_low / (r_low + needed))
        sonic = inner & (np.where(back, -through, through) > limit)
        self.offered[axis] = np.where(back, from_high + r_high * total, from_low - r_low * total)
        if sonic.any():
            self.throat_mach = max(self.throat_mach, float(mach[sonic].max()))
        return np.where(sonic, np.where(back, -1, 1), 0), needed

    def _pressure(self, free, resist):
        """One Newton step for the cell pressures; returns edge mass flows and the change of p."""

        rows, cols = self.shape
        self.choked = np.zeros(cols, bool)
        if self.gas:
            out = self.m_row[:, -1]
            slope, _ = self._limit(
                out, self.temperature()[:, -1], self.p[-1], self.h[-1] * self.g.length["N"][-1]
            )
            total = np.maximum(out.sum(0), 0.0)
            self.choked = self.open[-1] & (slope * total > self.outside)
        current = self.p.ravel()
        self.throat = [np.zeros(op["shape"], int) for op in self.ops]
        self.offered = [None, None]  # pressure at each edge as the cell upstream of it reaches it
        self.throat_mach = 0.0
        # Nothing chokes while the fastest layer stays below half the speed of sound.
        sound = math.sqrt(self.gamma * self.r_gas * self.s.temperature)
        fast = self.gas and (self.u**2).sum(0).max() > (0.5 * sound) ** 2
        matrix, unbalance, kept = self.wall_cells, np.zeros(rows * cols), []
        for axis, op in enumerate(self.ops):
            low, high = op["low"], op["high"]
            resistance, supply = np.zeros(op["shape"]), np.zeros(op["shape"])
            resistance[op["at_low"]] += resist[low]
            resistance[op["at_high"]] += resist[high]
            supply[op["at_low"]] += resist[low] * free[low]
            supply[op["at_high"]] += resist[high] * free[high]
            if axis == 0:
                supply[0] += self.p_in
                supply[-1] -= np.where(self.choked, 0.0, self.outside)
                if self.gas:
                    resistance[-1] += np.where(self.choked, slope, 0.0)
            drive = op["drive"]
            if fast:
                sonic, inner_slope = self._throats(axis, op, free, resist)
                self.throat[axis] = sonic
                if sonic.any():
                    # the pressure downstream of a choked edge has no say in its flow
                    for sign, where, side in ((1, op["at_low"], low), (-1, op["at_high"], high)):
                        r, f = np.zeros(op["shape"]), np.zeros(op["shape"])
                        r[where], f[where] = resist[side], resist[side] * free[side]
                        on = sonic == sign
                        resistance = np.where(on, r + inner_slope, resistance)
                        supply = np.where(on, f, supply)
                    drive = (
                        _scaled(drive, (sonic == 0).ravel().astype(float))
                        + _scaled(op["from_low"].tocsr(), (sonic > 0).ravel().astype(float))
                        - _scaled(op["from_high"].tocsr(), (sonic < 0).ravel().astype(float))
                    ).tocsr()
            conductance = np.where(op["open"], 1 / np.where(resistance > 0, resistance, 1.0), 0.0).ravel()
            flow = conductance * (supply.ravel() + drive @ current)
            if self.gas:  # density follows the pressure of the cell
                left, right = np.zeros(op["shape"]), np.zeros(op["shape"])
                left[op["at_low"]] = resist[low] / self.p
                right[op["at_high"]] = resist[high] / self.p
                sonic = self.throat[axis]
                left, right = np.where(sonic < 0, 0.0, left), np.where(sonic > 0, 0.0, right)
                drive = drive + _scaled(op["left"], flow * left.ravel())
                drive = drive + _scaled(op["right"], flow * right.ravel())
            drive = _scaled(drive.tocsr(), conductance)
            matrix = matrix + op["out"] @ drive
            unbalance -= op["out"] @ flow
            kept.append((flow, drive))
        change = self._linear(matrix, unbalance)
        if self.gas:
            change *= min(1.0, 0.5 / max(np.abs(change / current).max(), 1e-300))
        flows = [
            (flow + drive @ change).reshape(op["shape"]) for (flow, drive), op in zip(kept, self.ops)
        ]
        if self.gas:
            self.p_out = np.where(self.choked, slope * flows[0][-1], self.outside)
        self.flows = flows
        balance = np.diff(flows[0], axis=0) + np.diff(flows[1], axis=1)
        self.imbalance = np.abs(balance).max() / max(abs(flows[0][0].sum()), 1e-300)
        return flows, change.reshape(rows, cols)

    def _linear(self, matrix, right):
        """Direct solve, reusing the last factorisation as a preconditioner while it is good."""

        if not right.any():
            return np.zeros_like(right)
        if self.lu is not None:
            size = right.size
            inner = [0]

            def count(_):
                inner[0] += 1

            solution, failed = gmres(
                matrix, right, x0=self.lu.solve(right), rtol=1e-9, restart=12, maxiter=1,
                M=LinearOperator((size, size), self.lu.solve), callback=count, callback_type="pr_norm",
            )
            if not failed and np.isfinite(solution).all():
                return solution
        self.lu = splu(matrix.tocsc())
        return self.lu.solve(right)

    def _sonic_edges(self):
        """Edges that gas leaves at the speed of sound, for the report; nothing is imposed here.

        A flow at an angle to the cells reaches the speed of sound before its part across an edge
        does, so the limit of a section is applied to the whole flow of each cell.  In the momentum
        balance along that flow, between the middle of the cell and the edges it leaves by, an edge
        counts with its length as seen by the flow: one that the flow runs along has no say.
        """

        marked = [throat != 0 for throat in self.throat]
        if self.offered[0] is None:
            return marked
        t = self.temperature()
        mean = (self.u * self.ds[:, None, None]).sum(1)
        seen, pressure, gap = (np.zeros(self.shape) for _ in range(3))
        exits = []
        for axis, (op, flow) in enumerate(zip(self.ops, self.flows)):
            for end, place, sign in ((op["low"], op["at_low"], 1), (op["high"], op["at_high"], -1)):
                leaves = op["open"][place] & (sign * flow[place] > 0)
                width = leaves * np.maximum(sign * (mean * self.g.nu[end]).sum(0), 0.0)
                width = width * self.g.length[end]
                behind = np.zeros(op["shape"])
                behind[op["at_high"] if sign > 0 else op["at_low"]] = self.h
                seen += width
                pressure += width * self.offered[axis][place]
                gap += width * behind[place]
                exits.append((axis, place, leaves))
        some = seen > 0
        some[-1] = False  # these leave by the outlet, which has its own limit
        share = np.where(some, seen, 1.0)
        whole = self.density() * _norm(self.u) * self.ds[:, None, None] * self.h
        needed, _ = self._limit(whole, t, self.p, self.h, gap / share > self.h * (1 + 1e-9))
        sonic = self.open & some & (needed * whole.sum(0) > pressure / share)
        for axis, place, leaves in exits:
            marked[axis][place] |= sonic & leaves
        return marked

    def sonic_sections(self):
        """``(edge rows with a choked throat, share of the leak through throats, share choked at all)``.

        The shares follow the flow: gas is marked where it passes a choked edge, and the marked part of
        what leaves is counted, for the last number with the choked part of the outlet.  Choked edges
        that lead straight to a choked outlet belong to it and are not called throats unless their gap
        is narrower (by 2 %); this only sorts what is reported.
        """

        row, col = self._sonic_edges()
        with_outlet = self.choked.copy()
        for k in range(self.shape[0] - 1, 0, -1):
            with_outlet &= row[k] & (self.h[k - 1] > 0.98 * self.h[-1])
            if not with_outlet.any():
                break
            row[k] &= ~with_outlet
        rows, cols = self.shape
        leaving = np.maximum(self.flows[0][-1], 0.0)
        at_outlet = leaving @ self.choked / max(leaving.sum(), 1e-300)
        places = np.nonzero(row.any(1) | np.append(col.any(1), False))[0]
        if not places.size:
            return places, 0.0, float(at_outlet)
        cell = np.arange(rows * cols).reshape(rows, cols)
        entering, marked = np.zeros(rows * cols), np.zeros(rows * cols)
        entering[cell[0]] += np.maximum(self.flows[0][0], 0.0)
        source, target, amount = [], [], []
        for q, sonic, before, after in (
            (self.flows[0][1:-1], row[1:-1], cell[:-1], cell[1:]),
            (self.flows[1][:, 1:-1], col[:, 1:-1], cell[:, :-1], cell[:, 1:]),
        ):
            into, origin, q = np.where(q > 0, after, before), np.where(q > 0, before, after), np.abs(q)
            np.add.at(entering, into, q)
            np.add.at(marked, into, q * sonic)
            source.append(origin.ravel())
            target.append(into.ravel())
            amount.append((q * ~sonic).ravel())
        scale = np.maximum(entering, 1e-12 * max(leaving.sum(), 1e-300))
        carried = csr_matrix(
            (np.concatenate(amount), (np.concatenate(target), np.concatenate(source))),
            (rows * cols, rows * cols),
        )
        part = splu((diags(scale * (1 + 1e-9)) - carried).tocsc()).solve(marked).reshape(rows, cols)
        part = np.clip(part[-1], 0.0, 1.0)
        total = max(leaving.sum(), 1e-300)
        return (
            places, float(leaving @ part / total),
            float(leaving @ np.where(self.choked, 1.0, part) / total),
        )

    # ---- outer loop
    _STATE = ("u", "p", "m_row", "m_col", "h_ex", "p_in", "u_in")

    def _pack(self) -> np.ndarray:
        return np.concatenate([getattr(self, name).ravel() for name in self._STATE])

    def _unpack(self, vector: np.ndarray) -> None:
        start = 0
        for name in self._STATE:
            old = getattr(self, name)
            setattr(self, name, vector[start : start + old.size].reshape(old.shape))
            start += old.size

    def _soften_start(self) -> None:
        """The first step knows no inertia; scale it (mass stays conserved) to a subsonic speed."""

        if not self.gas:
            return
        sound = math.sqrt(self.gamma * self.r_gas * self.s.temperature)
        factor = min(1.0, 0.4 * sound / max(np.abs(self.u).max(), 1e-300))
        self.u, self.m_row, self.m_col = self.u * factor, self.m_row * factor, self.m_col * factor
        self.h_ex = np.zeros_like(self.h_ex)

    def run(self, relaxation: float, memory: int = 8, plain: int = 5) -> tuple[bool, int, list[float]]:
        """Anderson-accelerated fixed-point iteration on the whole state."""

        s, history = self.s, []
        states, residuals = [], []
        measured = self.u.size + self.p.size  # the mix is chosen on velocity and pressure
        p_slice = slice(self.u.size, measured)
        safe, rescues = None, 0
        for iteration in range(1, self.limit + 1):
            before = self._pack()
            try:
                self.step()
                broken = not np.isfinite([self.flow_in, self.change_u, self.change_p]).all()
            except RuntimeError:  # singular pressure matrix: the iteration has left the physical range
                broken = True
            if broken:
                # An extrapolated state was too far off: go on from the last one that was not.
                if safe is None or rescues == 10:
                    return False, iteration, [*history, math.nan]
                self._unpack(safe.copy())
                self.lu = None
                states.clear()
                residuals.clear()
                plain, rescues, safe = iteration + 5, rescues + 1, None
                continue
            history.append(float(self.flow_in))
            if iteration == 1:
                self._soften_start()
                continue
            settled = self.outside <= s.outlet_pressure or bool(self.choked[self.open[-1]].all())
            self.outside = max(s.outlet_pressure, 0.8 * self.outside)
            if settled and self.change_u < s.tolerance and self.change_p < s.tolerance:
                return True, iteration, history
            # Damping acts on the whole update, never inside the equations: there it would shift the
            # interpolated edge flows, and with them the converged answer.
            after = self._pack()
            change = after - before
            safe = after = before + relaxation * change
            if iteration <= plain:
                self._unpack(after)
                continue
            weight = np.full(measured, 1 / max(np.abs(self.u).max(), 1e-300) / self.u.size**0.5)
            weight[p_slice] = 1 / s.inlet_pressure / self.p.size**0.5
            states.append(after)
            residuals.append(change[:measured])
            if len(states) > memory:
                states.pop(0)
                residuals.pop(0)
            if len(states) < 2:
                continue
            steps = np.array([b - a for a, b in zip(residuals[:-1], residuals[1:])]) * weight
            gram = steps @ steps.T
            gram[np.diag_indices_from(gram)] += 1e-14 * np.trace(gram) + 1e-300
            mix = np.linalg.solve(gram, steps @ (residuals[-1] * weight))
            mixed = after.copy()
            for factor, a, b in zip(mix, states[:-1], states[1:]):
                mixed -= factor * (b - a)
            if np.isfinite(mixed).all() and (
                not self.gas or mixed[p_slice].min() > 0.2 * self.p.min()
            ):
                self._unpack(mixed)
            else:
                states.clear()
                residuals.clear()
        return False, self.limit, history


# --------------------------------------------------------------------------- public entry
def _connected(active: np.ndarray) -> tuple[np.ndarray, bool]:
    """Keep the open cells joined to the inlet or outlet edge; tell whether any joins both."""

    parts, _ = label(active)
    first, last = set(parts[0]) - {0}, set(parts[-1]) - {0}
    through = first & last
    return np.isin(parts, list(through)), bool(through)


def solve_crack_gap3d(x, y, zmin, zmax, settings: Gap3DSettings | None = None, **options) -> Gap3DResult:
    """Steady flow through the sheet between ``zmin`` and ``zmax`` (project grids, metres).

    Options are the fields of :class:`Gap3DSettings`.  The two edges along the flow are closed.
    """

    started = time.perf_counter()
    if settings is None:
        settings = Gap3DSettings(**options)
    elif options:
        raise ValueError("crack_gap3d: give either settings or options, not both.")
    settings = settings.validated()
    x_axis, y_axis = _axis(x, 0, "x"), _axis(y, 1, "y")
    lower, upper = np.asarray(zmin, float), np.asarray(zmax, float)
    if lower.shape != (y_axis.size, x_axis.size) or upper.shape != lower.shape:
        raise ValueError("crack_gap3d: zmin and zmax must have the shape (len(y), len(x)).")
    if not (np.isfinite(lower).all() and np.isfinite(upper).all()):
        raise ValueError("crack_gap3d: zmin and zmax must be finite.")
    if x_axis[0] > x_axis[-1]:
        x_axis, lower, upper = x_axis[::-1], lower[:, ::-1], upper[:, ::-1]
    if y_axis[0] > y_axis[-1]:
        y_axis, lower, upper = y_axis[::-1], lower[::-1], upper[::-1]
    along_y = settings.flow_direction[1] == "y"
    if settings.refinement is None:
        fine = int(np.clip(12000 // ((x_axis.size - 1) * (y_axis.size - 1)), 2, 4))
        refine = (1, fine) if along_y else (fine, 1)
    else:
        refine = tuple(int(r) for r in settings.refinement)
    if refine != (1, 1):
        fine_x, fine_y = _subdivide(x_axis, refine[0]), _subdivide(y_axis, refine[1])
        points = np.stack(np.meshgrid(fine_y, fine_x, indexing="ij"), -1)
        lower = RegularGridInterpolator((y_axis, x_axis), lower)(points)
        upper = RegularGridInterpolator((y_axis, x_axis), upper)(points)
        x_axis, y_axis = fine_x, fine_y

    # Solver frame: flow towards increasing row.
    backwards = settings.flow_direction[0] == "-"

    def to_solver(a):
        a = a if along_y else np.swapaxes(a, 0, 1)
        return a[::-1] if backwards else a

    def from_solver(a, axis=0):
        a = np.flip(a, axis) if backwards else a
        return a if along_y else np.swapaxes(a, axis, axis + 1)

    rows_axis, cols_axis = (y_axis, x_axis) if along_y else (x_axis, y_axis)
    if backwards:
        rows_axis = -rows_axis[::-1]
    sheet = _Sheet(cols_axis, rows_axis, to_solver(lower), to_solver(upper), settings.contact_threshold)
    active, passes = _connected(sheet.open)

    def cartesian(pair):
        v = pair[0][..., None] * sheet.t1 + pair[1][..., None] * sheet.t2
        v = np.where(active[..., None], v, np.nan)
        if backwards:
            v = v * np.array([1.0, -1.0, 1.0])
        return v if along_y else v[..., [1, 0, 2]]

    notes: list[str] = []
    layers = int(settings.layers)
    common = dict(
        x_edges=x_axis, y_edges=y_axis, layer_edges=_layers(layers, settings.stretching)[0],
        face_gap=from_solver(np.where(active, sheet.gap, np.nan)),
    )

    def without_flow(flow: float, converged: bool, iterations: int, note: str) -> Gap3DResult:
        nothing = np.full(sheet.shape, np.nan)
        return Gap3DResult(
            mass_flow_kg_s=flow, mass_flow_out_kg_s=flow, choked=False, max_mach=flow,
            max_reynolds=flow, converged=converged, iterations=iterations,
            seconds=time.perf_counter() - started, warnings=[*notes, note],
            face_pressure=from_solver(nothing),
            face_mass_flux=from_solver(np.full((*sheet.shape, 3), np.nan)),
            outlet_pressure=np.full(sheet.shape[1], settings.outlet_pressure), choked_fraction=0.0,
            max_turn_degrees=0.0, max_cell_imbalance=flow,
            layer_velocity=from_solver(np.full((layers, *sheet.shape, 3), np.nan), 1),
            layer_temperature=from_solver(np.full((layers, *sheet.shape), np.nan), 1),
            history=np.zeros(0), **common,
        )

    if not passes:
        return without_flow(
            0.0, True, 0, "no open path joins the inlet edge to the outlet edge: the flow is zero"
        )

    relaxation, iterations = settings.relaxation, 0
    for _ in range(3):
        solver = _Solver(sheet, active, settings)
        with np.errstate(all="ignore"):
            converged, count, history = solver.run(relaxation)
        iterations += count
        if math.isfinite(history[-1]):
            break
        relaxation /= 2
        notes.append(f"the iteration broke down and was restarted with relaxation {relaxation:g}")
    else:
        return without_flow(
            math.nan, False, iterations,
            "not converged: the iteration broke down three times, no steady flow was found and none is "
            "returned",
        )
    if not converged:
        tail = history[-20:]
        spread = (max(tail) - min(tail)) / max(abs(tail[-1]), 1e-300)
        notes.append(
            f"not converged after {iterations} iterations: no steady flow was found, the numbers are not "
            f"a result (last 20 flow values spread {spread:.1e}, largest change of speed "
            f"{solver.change_u:.1e})"
        )

    # ---- summary numbers
    flux = solver.mass_flux()
    reynolds = np.where(active, 2 * _norm(flux) / solver.mu, 0.0)
    max_re = float(reynolds.max())
    max_mach = 0.0
    temperature = solver.temperature()
    if solver.gas:
        sound = np.sqrt(solver.gamma * solver.r_gas * temperature)
        mass = solver.density() * solver.ds[:, None, None]
        speed = _norm(flux) / (mass.sum(0) * solver.h)
        mean_sound = (mass * sound).sum(0) / mass.sum(0)
        max_mach = float(np.where(active, speed / mean_sound, 0.0).max())
        end = solver.m_row[:, -1].sum(0) / (solver.h[-1] * sheet.length["N"][-1])
        speed = end * solver.r_gas / (solver.p_out * (solver.ds[:, None] / temperature[:, -1]).sum(0))
        max_mach = max(max_mach, float(np.where(active[-1], speed / mean_sound[-1], 0.0).max()))
        max_mach = max(max_mach, solver.throat_mach)
    turn = 0.0
    turned_fast = False
    for angle, op, inner in (
        (sheet.turn_row, solver.ops[0], np.s_[1:-1, :]), (sheet.turn_col, solver.ops[1], np.s_[:, 1:-1])
    ):
        angle = np.where(op["open"][inner], angle, 0.0)
        if angle.size:
            turn = max(turn, float(angle.max()))
            near = reynolds[:-1] if op is solver.ops[0] else reynolds[:, :-1]
            turned_fast |= bool(((angle > FOLD_ANGLE) & (near > REYNOLDS_FOLDS)).any())
    if max_re > REYNOLDS_LAMINAR:
        action = (
            "an algebraic eddy viscosity (Cess) is blended in from there"
            if settings.turbulence == "auto"
            else "the laminar solution returned there is not physical"
        )
        notes.append(
            f"Reynolds number reaches {max_re:.0f}; steady laminar flow is not valid above about "
            f"2300: {action}"
        )
    if turned_fast:
        notes.append(
            f"folds sharper than {FOLD_ANGLE:.0f} degrees carry Reynolds numbers above "
            f"{REYNOLDS_FOLDS:.0f}: steady flow is doubtful there and the bend loss is held at its last "
            "tabulated value"
        )
    if turn > _BEND_TURN[-1] and settings.bend_losses:
        notes.append(f"folds up to {turn:.0f} degrees use the bend loss of {_BEND_TURN[-1]:.0f} degrees")
    places, inside, anywhere = solver.sonic_sections()
    if places.size:
        place = 1e3 * abs(rows_axis[places[0]] - rows_axis[0])
        notes.append(
            f"the gas reaches the speed of sound inside the crack, first {place:.3g} mm behind the inlet "
            f"edge ({100 * inside:.0f} % of the leak passes such a section); from there the flow is taken "
            "as subsonic, with the loss of a shock at the section, which does not change the leak"
        )
    choked = solver.choked & active[-1]
    outlet = np.where(active[-1], solver.p_out, np.nan)
    return Gap3DResult(
        mass_flow_kg_s=float(solver.flow_in), mass_flow_out_kg_s=float(solver.flow_out),
        choked=bool(choked.any() or places.size), max_mach=max_mach, max_reynolds=max_re, converged=converged,
        iterations=iterations, seconds=time.perf_counter() - started, warnings=notes,
        face_pressure=from_solver(np.where(active, solver.p, np.nan)),
        face_mass_flux=from_solver(cartesian(flux)), outlet_pressure=outlet,
        choked_fraction=float(choked.sum() / max(active[-1].sum(), 1)), max_turn_degrees=turn,
        max_cell_imbalance=float(solver.imbalance),
        layer_velocity=from_solver(cartesian(solver.u), 1),
        layer_temperature=from_solver(np.where(active, temperature, np.nan), 1),
        history=np.array(history), choked_inside=inside, choked_share=anywhere, **common,
    )
