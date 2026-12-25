"""Compressible gas flow in the thin gap of a :class:`CrackNetwork`.

The gap is averaged across its thickness; the unknowns live on the mid-surface.
``m`` is the mass flow per width (kg/s/m), ``u = m / (rho h)`` the mean velocity.

Solved on the surface (balance laws, ideal gas between walls at the given temperature):

* mass: ``div m = 0``, node by node, across folds, branches and holes;
* momentum, with the gas acceleration, in its total-pressure (Crocco) form

      R T_w grad(ln p + B) = beta u x curl(u) - 2 tau / (rho h)

  with ``M = m sqrt(R T_w) / (p h)``.  The unknown is ``P = p0^2 / (2 R T_w)`` with
  ``p0 = p exp(B)``, and ``B(M)`` holds everything the acceleration costs.  ``p0`` is
  continuous where the gap jumps and where three or more faces meet, and falls at folds
  (below); it equals the pressure when the gas is slow.  In creeping flow the equation reduces to
  ``m = -h^3/(12 mu) grad(p^2 / (2 R T_w))``, the cubic law;
* choking: for a given ``p0`` the flow per area ``p0 M exp(-B) / sqrt(R T_w)`` has a
  maximum.  No section carries more.  The limit is where the mean speed reaches the speed
  of sound (Mach 1 within 2 %).  When the outlet is at that limit its pressure is free and
  the flow no longer depends on the pressure outside.  Past a choked throat the flow is
  taken as subsonic: the total pressure drops at the throat as in a shock standing there.

Computed beforehand, not fitted: the energy balance.  The walls keep their temperature but
the gas between them does NOT: it cools as it accelerates, is heated by friction and by the
walls.  The thin-gap mass, momentum and energy equations of laminar air were marched from
creeping flow to Mach 1 (``_PROFILE_*`` below).  With lengths scaled by ``m h / mu`` they
have no parameter left but gamma and Pr, so ``beta``, the wall friction and the mean
temperature are functions of ``M`` alone.  At Mach 1 the mean temperature is 0.81 ``T_w``,
``beta`` 0.89 (over ``m^2 R T_w / (p h)``) and the friction 2.2 times that of slow gas.  Gas
kept at the wall temperature would carry 12 % (short gaps) to 1 % (long gaps) less when
choked.  Turbulent gas: mean temperature from the averaged momentum and energy balances.

* The friction that acceleration adds is counted with the acceleration (in ``B``), so it
  also acts where the gas speeds up or slows down because the gap changes.  The profile
  still follows from ``M`` only: tested to 0.5 % on tapered laminar gaps.  Very short
  throats and sudden steps are outside this step.
* Viscosity is that of ``T_w``.  Sutherland's law would add 0.1 % to 0.6 % when choked.
* The tables are for air (gamma 1.4, Pr 0.705).  gamma 1.3 changes the choked flow of a
  laminar plate by -0.3 % (long) to -1.6 % (short); a warning says so.
* The tables stop at Mach 1.  The equations go a little further, over a distance shorter
  than the gap, where they no longer hold.  Stopping lowers the flow by at most 0.1 %.
* A fixed ``momentum_coefficient`` switches all this off: gas at wall temperature,
  given ``beta``, friction of the parabola, choking at ``M = 1 / sqrt(beta)``.

Modelled (published correlations, no fitted number of our own):

* wall friction: Churchill (1977), smooth wall, evaluated at the laminar-equivalent
  Reynolds number ``2/3 Re`` of Jones (1976), ``Re = 2 m / mu``.  It is the exact
  ``96 / Re`` of the parabola and covers transition and turbulence;
* turbulent ``beta``: ``1 + f / (8 kappa^2)`` (logarithmic profile); turbulent wall heat:
  Colburn's analogy with the recovery factor ``Pr^(1/3)``.  Laminar and turbulent values
  are blended with Churchill's own laminar weight (the blend is our choice);
* folds (``bend_losses``): where two faces meet at an angle the pressure falls by
  ``K rho V^2 / 2``, ``V`` being the velocity across the fold, half of it with the gap of
  either side.  ``K(angle, Re_h = m / mu)`` is ``bend_loss_coefficient`` of
  ``crack_gap3d``, from 2D laminar solutions of a single bend with equal gaps;
* entrance loss and exit recovery: coefficients given by the user, off by default.

About the loss at folds:

* The velocity along a long straight fold does not change what happens across it, so only
  the part across counts; the wall friction it adds near the fold is left out.
* The table ends at 130 degrees and Re_h = 500 and its last values are used beyond;
  a warning says so.  Below Re_h = 10 the loss is made linear in the velocity.
* Folds are added up at full value.  In our own 2D solutions of two opposite bends of 45
  and 90 degrees (Re_h 60 to 300) the pair cost 0.97 to 1.03 times two single bends down
  to a spacing of 6 gaps.  Closer folds, folds of the same sense and faster gas are untested.
* A smooth curve made of many facets costs nothing in the limit: ``K`` falls with about the
  square of the angle.
* The end of a fold at an opening has the outside pressure on both sides and no loss.
* Junctions of three or more open faces get NO loss.  In our 2D solutions of Y and T
  junctions (Re_h 10 to 500) the loss of a stream depended on how the flow divides, not on
  its turn: between -0.1 and 0.8 dynamic heads of the undivided stream above Re_h = 150,
  0.16 to 0.52 for equal branches at 30 or 60 degrees where the table gives 0.04 to 0.27.
  Only with the third arm at rest was it that of a bend (within 6 % at 60 and 90 degrees).
* It is no second count of the turning term below.  That one acts in the surface, square
  to the flow, and does no work; this one is lost in the plane across the thickness.

The turning term ``u x curl(u)`` may have no steady solution when the gap jumps from
face to face at high Reynolds number (raw simulated cracks, one gap per face).  Then
only the share that could be solved is kept, and the result says so.  The term is
perpendicular to the flow and does no work, and the flow without it loses the least to
friction.  Apart from the dynamic heads at the openings it can therefore only lower the
flow, and by the square of its share while it is small.  What decides is
``N = 0.05 Re h / face size``, the distance over which friction stops a sideways motion
over the size of the faces.  On a raw simulated crack the loss was 30 to 55 ``N^2`` per
cent up to ``N = 0.05``, depending on how the curl is discretised; above ``N`` of about
0.3 it grows more slowly than the square.

Not modelled: roughness finer than the faces, losses at junctions, separation at
sudden gap changes, turbulent or compressible effects in the loss of a fold, developing profiles, heating of the walls, rarefaction.

The equations are discretised with bilinear finite elements on the faces and
solved by a damped Newton method.
"""

from __future__ import annotations

import math
import time
from collections.abc import Mapping
from dataclasses import dataclass, field

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.sparse import bmat, coo_matrix, csc_matrix, csr_matrix, diags, identity
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import LinearOperator, gmres, splu

from dem_crack_mesher.flow.crack_gap3d import bend_loss_coefficient
from dem_crack_mesher.flow.crack_network import CrackNetwork

INLET_CONDITIONS = ("static", "reservoir")
KARMAN = 0.41
ONE_BY_ONE = 20  # sweeps in which every point adapts its profile by itself
TOGETHER = 8  # sweeps remembered after that
SLOWEST_FOLD, FASTEST_FOLD = 10.0, 500.0  # Re_h covered by the table of bend losses
LARGEST_TURN = 130.0  # degrees, likewise
SLIGHT = 1.0e-6  # linear resistance of a fold as a share of that of the faces beside it
SMALLEST_TURN = 1.0  # degrees; K of the table is below 3e-5 there
TURNING_ITERATIONS = 60  # spent on the turning term before the share reached is accepted
FRICTION_REYNOLDS_LIMIT = 1.0e6

_GAUSS = 1.0 / math.sqrt(3.0)
_XI = np.array([-1.0, 1.0, 1.0, -1.0])
_ET = np.array([-1.0, -1.0, 1.0, 1.0])
_GX, _GE = _XI * _GAUSS, _ET * _GAUSS
_SHAPE = 0.25 * (1.0 + np.outer(_GX, _XI)) * (1.0 + np.outer(_GE, _ET))  # (point, corner)
_D_XI = 0.25 * _XI * (1.0 + np.outer(_GE, _ET))
_D_ET = 0.25 * _ET * (1.0 + np.outer(_GX, _XI))


# --------------------------------------------------------------------------- interface
@dataclass(frozen=True)
class NetworkFlowSettings:
    """Loads (absolute pressures, Pa), gas and numerical options."""

    inlet_pressure: float = 501325.0
    outlet_pressure: float = 101325.0
    # one pressure per ``hole:<name>`` tag, keyed by the name with or without "hole:"
    hole_pressures: Mapping[str, float] = field(default_factory=dict)
    temperature: float = 298.15
    dynamic_viscosity: float = 1.831e-5
    gas_constant: float = 287.05
    heat_capacity_ratio: float = 1.4  # converts speeds to Mach numbers; the tables are for 1.4
    # "static": the given pressure acts in the inlet section itself (as a fixed-value
    # patch does in a CFD run); "reservoir": it is the pressure of still gas upstream
    inlet_condition: str = "static"
    entrance_loss: float = 0.0  # K in K rho u^2 / 2, with the reservoir condition
    exit_loss: float = 1.0  # share of the leaving dynamic head that is lost, 0 to 1
    momentum_coefficient: float | None = None  # fixes beta, gas at wall temperature
    contact_gap: float = 1.0e-9  # gaps up to this value count as touching (m)
    refinement: int = 1  # every face is split into refinement x refinement
    # Curl of the velocity in the momentum balance ("turning"): "auto" keeps as much as
    # has a steady solution and says so, "off" leaves the term out
    turning: str = "auto"
    # pressure loss where the gas crosses a fold between two faces
    bend_losses: bool = True
    max_iterations: int = 300
    tolerance: float = 1.0e-8

    def check(self) -> None:
        def number(value: object) -> bool:
            return isinstance(value, (int, float, np.integer, np.floating)) and not isinstance(
                value, bool
            )

        def fail(message: str) -> None:
            raise ValueError(f"network flow: {message}")

        for name in (
            "inlet_pressure",
            "outlet_pressure",
            "temperature",
            "dynamic_viscosity",
            "gas_constant",
            "tolerance",
        ):
            value = getattr(self, name)
            if not (number(value) and math.isfinite(value) and value > 0.0):
                fail(f"{name} must be a finite number > 0.")
        for name, value in self.hole_pressures.items():
            if not (number(value) and math.isfinite(value) and value > 0.0):
                fail(f"the pressure of hole {name!r} must be a finite number > 0.")
        if not (number(self.heat_capacity_ratio) and 1.0 <= self.heat_capacity_ratio < 2.0):
            fail("heat_capacity_ratio must be between 1 and 2.")
        if self.inlet_condition not in INLET_CONDITIONS:
            fail(f"inlet_condition must be one of {INLET_CONDITIONS}.")
        if not (number(self.entrance_loss) and 0.0 <= self.entrance_loss < math.inf):
            fail("entrance_loss must be >= 0.")
        if self.entrance_loss > 0.0 and self.inlet_condition != "reservoir":
            fail("entrance_loss needs inlet_condition = 'reservoir'.")
        if not (number(self.exit_loss) and 0.0 <= self.exit_loss <= 1.0):
            fail("exit_loss must be between 0 and 1.")
        if not isinstance(self.bend_losses, (bool, np.bool_)):
            fail("bend_losses must be True or False.")
        if self.turning not in ("auto", "off"):
            fail("turning must be 'auto' or 'off'.")
        beta = self.momentum_coefficient
        if beta is not None and not (number(beta) and 1.0 <= beta < 2.0):
            fail("momentum_coefficient must be empty or between 1 and 2.")
        if not (number(self.contact_gap) and 0.0 <= self.contact_gap < math.inf):
            fail("contact_gap must be >= 0.")
        for name in ("refinement", "max_iterations"):
            value = getattr(self, name)
            if isinstance(value, bool) or not isinstance(value, (int, np.integer)) or value < 1:
                fail(f"{name} must be an integer >= 1.")


@dataclass(frozen=True)
class NetworkFlowResult:
    """Integrated quantities and one value per face of the given network.

    ``choked`` means that part of the flow is sonic and that the inlet flow no
    longer follows the outlet pressure; ``choked_outlet_fraction`` is the share of
    the leaving mass that passes a sonic outlet section.  ``max_mach`` uses the
    adiabatic speed of sound of the (cooled) gas; ``mach_limit`` is the choking value of
    the model where that maximum occurs: 1 within 2 %, or ``1 / sqrt(gamma beta)`` when
    ``momentum_coefficient`` is given.
    """

    mass_flow_kg_s: float
    mass_flow_out_kg_s: float
    hole_mass_flow_kg_s: dict[str, float]  # positive into the crack
    mass_balance_error: float
    choked: bool
    choked_outlet_fraction: float
    outlet_sensitivity: float  # -d ln(inlet flow) / d ln(outlet pressure)
    max_mach: float
    mach_limit: float
    max_reynolds: float
    turning_share: float  # active share of the turning term, 1 = complete balance
    converged: bool
    iterations: int
    seconds: float
    face_pressure_pa: np.ndarray  # static; NaN on closed or isolated faces
    face_mass_flux: np.ndarray  # (M, 3), kg/s/m, zero on closed faces
    face_mach: np.ndarray
    warnings: list[str]


# --------------------------------------------------------------------------- laminar profile
# Computed for air (gamma = 1.4, Pr = 0.705, constant viscosity) between walls at T_w.
# With U = u / c, c = sqrt(R T_w), t = T / T_w, P = p h / (m c) = 1 / M, lengths over
# m h / mu, q = P U / t, W = -integral(q_X dY) and k = (gamma - 1) / gamma:
#     q U_X + W U_Y = -P_X + U_YY,   q t_X + W t_Y = k (U P_X + U_Y^2) + t_YY / Pr
# marched from the parabola at P = 40; second order in Y, extrapolated in step and grid,
# converged to 3e-4.  Values at M = 0 ... 1.325 in 20 steps.  _PROFILE_BETA is the
# momentum flux over m^2 R T_w / (p h), _PROFILE_FRICTION the wall shear over 12 mu m R
# T_w / (p h^2), _PROFILE_SPEED the mean speed over the speed of sound at the mean
# temperature, _PROFILE_TEMPERATURE the mean temperature (by mass flow) over T_w.
# tests/test_crack_network_flow.py marches the equations again.
_END = 1.325
_PROFILE_MACH = np.linspace(0.0, _END, 21)
_PROFILE_BETA = np.array(
    [1.2, 1.19897, 1.19585, 1.19059, 1.18314, 1.17348, 1.16168, 1.14785, 1.13219, 1.11494]
    + [
        1.09636,
        1.07673,
        1.05632,
        1.03539,
        1.01417,
        0.99284,
        0.97158,
        0.95052,
        0.92975,
        0.90936,
        0.88941,
    ]
)
_PROFILE_FRICTION = np.array(
    [1.0, 1.00083, 1.00333, 1.0076, 1.01383, 1.02227, 1.03332, 1.04746, 1.06528, 1.0875]
    + [
        1.11496,
        1.14865,
        1.18983,
        1.24012,
        1.30165,
        1.37735,
        1.4714,
        1.58994,
        1.74245,
        1.94437,
        2.22264,
    ]
)
_PROFILE_SPEED = np.array(
    [0.0, 0.05597, 0.11179, 0.16733, 0.22244, 0.27696, 0.33078, 0.38377, 0.43586, 0.48701]
    + [
        0.53719,
        0.58643,
        0.63476,
        0.68224,
        0.72893,
        0.77492,
        0.82028,
        0.86509,
        0.90944,
        0.9534,
        0.99704,
    ]
)
_PROFILE_TEMPERATURE = np.array(
    [1.0, 0.99932, 0.99725, 0.99376, 0.98884, 0.98248, 0.97477, 0.96583, 0.95582, 0.94494, 0.93339]
    + [0.92136, 0.90904, 0.89659, 0.88414, 0.8718, 0.85965, 0.84776, 0.83617, 0.82491, 0.81402]
)
# Turbulent mean temperature over T_w from the averaged momentum and energy balances,
# wall heat by the Colburn analogy (St = f / 8 Pr^(-2/3)) and recovery Pr^(1/3).  The
# friction factor drops out; beta between 1 and 1.05 changes it by less than 1e-4.
_TURBULENT_TEMPERATURE = np.array(
    [1.0, 0.99944, 0.99777, 0.99499, 0.99113, 0.9862, 0.98026, 0.97335, 0.96555, 0.95694]
    + [
        0.9476,
        0.93761,
        0.92707,
        0.91606,
        0.90466,
        0.89295,
        0.88101,
        0.8689,
        0.85668,
        0.8444,
        0.83211,
    ]
)


class _Table:
    """Values and slopes of a smooth function of ``M`` in ``[0, _END]``, quick to look up."""

    cells = 4000

    def __init__(self, function) -> None:
        place = np.linspace(0.0, _END, self.cells + 1)
        step = _END / self.cells
        value, slope = function(place), step * function(place, 1)
        rise = np.diff(value)
        self.parts = (
            value[:-1],
            slope[:-1],
            3.0 * rise - 2.0 * slope[:-1] - slope[1:],
            slope[:-1] + slope[1:] - 2.0 * rise,
        )
        self.step = step

    def __call__(self, mach: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        place = mach / self.step
        cell = np.minimum(place.astype(np.int64), self.cells - 1)
        x = place - cell
        a, b, c, d = (part[cell] for part in self.parts)
        return a + x * (b + x * (c + x * d)), (b + x * (2.0 * c + 3.0 * x * d)) / self.step


def _spline(values: np.ndarray, start: float = 0.0) -> CubicSpline:
    return CubicSpline(_PROFILE_MACH, values, bc_type=((1, start), "not-a-knot"))


def _head_spline(beta: CubicSpline, excess=None) -> CubicSpline:
    """``B / M^2`` with ``B = integral of M d(beta M) + excess * (1 / M - M d(beta M) / dM) dM``.

    ``excess`` is the share of the wall friction of a plane gap that comes from the
    acceleration.  With dP + d(beta M) = -12 phi M dX it amounts to that second term.
    """

    fine = np.linspace(0.0, _END, 1201)
    inertia = fine**2 * (beta(fine) + fine * beta(fine, 1))  # M^2 d(beta M) / dM
    rate = inertia if excess is None else inertia + excess(fine) * (1.0 - inertia)
    share = rate[1:] / fine[1:] ** 2  # dB / d ln M over M^2, smooth
    share = CubicSpline(np.r_[-fine[8:0:-1], fine[1:]], np.r_[share[7::-1], share])
    head = CubicSpline(fine, fine * share(fine)).antiderivative()(fine)
    ratio = head[1:] / fine[1:] ** 2
    ratio[:12] = 0.5 * share(0.0) + (ratio[12] - 0.5 * share(0.0)) * (fine[1:13] / fine[13]) ** 2
    return CubicSpline(
        fine[::12], np.r_[0.5 * share(0.0), ratio][::12], bc_type=((1, 0.0), "not-a-knot")
    )


_laminar_beta, _cooling = _spline(_PROFILE_BETA), _spline(_TURBULENT_TEMPERATURE)
_extra_friction = _spline(1.0 - _PROFILE_TEMPERATURE / _PROFILE_FRICTION)
_LAMINAR_BETA = _Table(_laminar_beta)
_LAMINAR_FRICTION = _Table(_spline(np.log(_PROFILE_TEMPERATURE)))
_LAMINAR_SPEED = _Table(_spline(_PROFILE_SPEED, 1.0 / math.sqrt(1.4)))
_LAMINAR_HEAD = _Table(_head_spline(_laminar_beta, _extra_friction))
_COOLING = _Table(_cooling)
_COOLING_LOG = _Table(_spline(np.log(_TURBULENT_TEMPERATURE)))
_COOLING_HEAD = _Table(_head_spline(_cooling))


@dataclass
class _Profile:
    """Gas between the walls at each point: laminar weight and turbulent ``beta``.

    ``plain`` switches the acceleration effects off: gas at wall temperature, given
    ``beta`` and the friction of the parabola.
    """

    weight: np.ndarray
    beta: np.ndarray
    plain: bool = False
    limit: np.ndarray = field(init=False)  # M at choking

    def __post_init__(self) -> None:
        mach = np.ones_like(self.beta)
        for _ in range(60):  # B grows like M^2: M dB/dM = 1, never past the table
            new = np.minimum(mach / np.sqrt(self.head(mach)[1]), _END)
            if np.abs(new - mach).max(initial=0.0) < 1.0e-14:
                break
            mach = new
        self.limit = mach
        self.limit_head = self.head(mach)[0]

    def pick(self, where: np.ndarray) -> _Profile:
        part = object.__new__(_Profile)
        part.plain = self.plain
        for name in ("weight", "beta", "limit", "limit_head"):
            setattr(part, name, getattr(self, name)[where])
        return part

    def _blend(self, laminar: _Table, other: _Table, mach: np.ndarray, factor=1.0):
        """Value and slope between the laminar and the turbulent table."""

        value, slope = laminar(mach)
        if self.weight.size and self.weight.min() == 1.0:  # laminar everywhere
            return value, slope
        value_two, slope_two = other(mach)
        rest = (1.0 - self.weight) * factor
        return self.weight * value + rest * value_two, self.weight * slope + rest * slope_two

    def head(self, mach: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """``B`` and ``dB / d ln M``."""

        if self.plain:
            return 0.5 * self.beta * mach**2, self.beta * mach**2
        inside = np.minimum(mach, _END)
        ratio, slope = self._blend(_LAMINAR_HEAD, _COOLING_HEAD, inside, self.beta)
        rate = inside**2 * (2.0 * ratio + inside * slope)
        return inside**2 * ratio + rate * np.log(np.maximum(mach / _END, 1.0)), rate

    def friction(self, mach: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Mean temperature over ``T_w`` and ``d ln / d ln M``.

        The drag follows the mean speed, hence the temperature.  What the laminar
        acceleration adds is part of ``head``, so that it also counts when the gas
        speeds up or slows down because the gap changes.
        """

        if self.plain:
            return np.ones_like(mach), np.zeros_like(mach)
        inside = np.minimum(mach, _END)
        value, slope = self._blend(_LAMINAR_FRICTION, _COOLING_LOG, inside)
        return np.exp(value), np.where(mach < _END, inside * slope, 0.0)

    def coefficient(self, mach: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """``beta`` and ``d ln beta / d ln M``."""

        if self.plain:
            return self.beta, np.zeros_like(mach)
        inside = np.minimum(mach, _END)
        value, slope = self._blend(_LAMINAR_BETA, _COOLING, inside, self.beta)
        return value, np.where(mach < _END, inside * slope, 0.0) / value

    def speed(self, mach: np.ndarray, gamma: float) -> np.ndarray:
        """Mean speed over the adiabatic speed of sound of the gas there."""

        sound = 1.0 / math.sqrt(gamma)
        if self.plain:
            return mach * sound
        inside = np.minimum(mach, _END)
        turbulent = inside * np.sqrt(_COOLING(inside)[0]) * sound
        return self.weight * _LAMINAR_SPEED(inside)[0] + (1.0 - self.weight) * turbulent


# --------------------------------------------------------------------------- correlations
def friction_ratio(reynolds: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``(phi, d ln phi / d ln Re, laminar weight)`` for smooth parallel plates.

    ``phi`` is the friction factor over ``96 / Re``.  Churchill, Chem. Eng. 84(24),
    1977, for tubes; Jones, J. Fluids Eng. 98, 1976, gives 2/3 Re for plates.
    """

    equivalent = np.asarray(reynolds, dtype=float) * (2.0 / 3.0)
    phi = np.ones_like(equivalent)
    slope = np.zeros_like(equivalent)
    weight = np.ones_like(equivalent)
    fast = equivalent > 200.0  # below, the correction is under 1e-20
    if fast.any():
        re = equivalent[fast]
        log = np.log(re / 7.0)
        a = (2.457 * 0.9 * log) ** 16
        b = (37530.0 / re) ** 16
        turbulent = (re / 8.0) ** 12 * (a + b) ** -1.5
        phi[fast] = (1.0 + turbulent) ** (1.0 / 12.0)
        weight[fast] = 1.0 / (1.0 + turbulent)
        growth = 12.0 - 1.5 * (a * 16.0 / log - 16.0 * b) / (a + b)
        slope[fast] = growth / 12.0 * turbulent / (1.0 + turbulent)
    return phi, slope, weight


def _turbulent_beta(reynolds: np.ndarray) -> np.ndarray:
    phi, _, _ = friction_ratio(reynolds)
    return 1.0 + 96.0 * phi / np.maximum(reynolds, 1000.0) / (8.0 * KARMAN**2)


# --------------------------------------------------------------------------- mesh
def _subdivide(network: CrackNetwork, level: int):
    """Corner points, gaps and vertex numbers of the ``level x level`` sub-faces.

    Also returns the parent of every sub-face and a function that splits tagged
    edges into the same sub-edges.
    """

    faces, gap = network.faces, network.gap
    points = network.vertices[faces]
    if level == 1:
        return points, gap, faces, np.arange(len(faces)), lambda edges: edges
    count = len(network.vertices)
    edges, face_edges, _ = network.edge_table()
    step = np.arange(level + 1) / level
    s, t = np.meshgrid(step, step, indexing="xy")  # s along corners 0-1, t along 0-3
    shape = np.stack(((1 - s) * (1 - t), s * (1 - t), s * t, (1 - s) * t), axis=-1)
    fine_points = np.einsum("jic,mcd->mjid", shape, points)
    fine_gap = np.einsum("jic,mc->mji", shape, gap)

    def on_edge(ids: np.ndarray, start: np.ndarray, stop: np.ndarray) -> np.ndarray:
        """Vertex numbers from ``start`` to ``stop`` along edges ``ids``, shape (K, level+1)."""

        inner = np.arange(1, level)
        forward = (start < stop)[:, None]
        place = np.where(forward, inner, level - inner)
        middle = count + ids[:, None] * (level - 1) + place - 1
        middle = np.where((ids < 0)[:, None], start[:, None], middle)  # collapsed side
        return np.column_stack((start, middle, stop))

    number = np.empty((len(faces), level + 1, level + 1), dtype=np.int64)
    first_inner = count + len(edges) * (level - 1)
    number[:, 1:-1, 1:-1] = first_inner + np.arange(len(faces) * (level - 1) ** 2).reshape(
        len(faces), level - 1, level - 1
    )
    a, b, c, d = faces.T
    number[:, 0, :] = on_edge(face_edges[:, 0], a, b)
    number[:, :, -1] = on_edge(face_edges[:, 1], b, c)
    number[:, -1, :] = on_edge(face_edges[:, 2], d, c)
    number[:, :, 0] = on_edge(face_edges[:, 3], a, d)

    def corners(values: np.ndarray) -> np.ndarray:
        cells = (values[:, :-1, :-1], values[:, :-1, 1:], values[:, 1:, 1:], values[:, 1:, :-1])
        stacked = np.stack(cells, axis=3)  # (M, level, level, corner, ...)
        return stacked.reshape((-1, *stacked.shape[3:]))

    fine_faces = corners(number)
    # np.stack put the corner axis before the coordinate axis
    cells = (
        fine_points[:, :-1, :-1],
        fine_points[:, :-1, 1:],
        fine_points[:, 1:, 1:],
        fine_points[:, 1:, :-1],
    )
    fine_corner_points = np.stack(cells, axis=3).reshape(-1, 4, 3)
    keys = edges[:, 0] * count + edges[:, 1]

    def split(tagged: np.ndarray) -> np.ndarray:
        low, high = np.sort(tagged, axis=1).T
        line = on_edge(np.searchsorted(keys, low * count + high), low, high)
        return np.column_stack((line[:, :-1].ravel(), line[:, 1:].ravel()))

    parent = np.repeat(np.arange(len(faces)), level * level)
    return fine_corner_points, corners(fine_gap), fine_faces, parent, split


@dataclass
class _Ports:
    """Boundary nodes with a given outside pressure."""

    names: list[str]
    dof: np.ndarray
    tag: np.ndarray  # index into names
    area: np.ndarray  # flow section of the node (m2)
    width: np.ndarray  # length of opening that belongs to the node (m)
    pressure: np.ndarray


@dataclass
class _Folds:
    """Ends of the sides where the two faces make an angle; one row per end."""

    corner: np.ndarray  # (K, 2) corner (4 * face + number) of either face at this end
    other: np.ndarray  # (K, 2) the same at the other end of the side
    turn: np.ndarray  # degrees

    def pick(self, where: np.ndarray) -> _Folds:
        return _Folds(self.corner[where], self.other[where], self.turn[where])


class _Mesh:
    """Open faces, their unknowns and the geometry of the integration points.

    An unknown is a vertex as seen by the faces that surround it and are joined
    through open edges.  Faces that meet only in a point, or along a line where the
    walls touch, therefore do not exchange gas.  The two sides of a fold have their own
    unknowns: the total pressure drops there.
    """

    def __init__(self, network: CrackNetwork, pressures: dict[str, float], options) -> None:
        points, gap, faces, parent, split = _subdivide(network, options.refinement)
        contact = options.contact_gap
        gap = np.where(gap > contact, gap, 0.0)
        keep = np.flatnonzero(gap.max(axis=1) > 0.0)
        turn = self._turns(points[keep]) if options.bend_losses else None
        tagged = [split(edges).ravel() for edges in network.edge_tags.values()]
        opening = np.unique(np.concatenate(tagged)) if tagged else np.zeros(0, dtype=int)
        labels, count, sides, folds, crowded = self._unknowns(faces[keep], gap[keep], turn, opening)
        fold_a, fold_b = labels.ravel()[folds.corner].T
        apart = fold_a != fold_b  # the end of a fold line is one point for both sides
        folds, fold_a, fold_b = folds.pick(apart), fold_a[apart], fold_b[apart]
        ports = self._find_ports(points, gap, faces, keep, labels, split, network, pressures)
        # keep the regions joined to two different openings
        region_count, region = connected_components(
            coo_matrix(
                (
                    np.ones(3 * len(keep) + len(fold_a)),
                    (
                        np.concatenate((np.repeat(labels[:, 0], 3), fold_a)),
                        np.concatenate((labels[:, 1:].ravel(), fold_b)),
                    ),
                ),
                shape=(count, count),
            ),
            directed=False,
        )
        touched = np.zeros((region_count, len(ports.names)), dtype=bool)
        touched[region[ports.dof], ports.tag] = True
        active = touched.sum(axis=1) >= 2
        self.pocket_pressure = np.full(len(faces), np.nan)
        if len(keep):
            home = region[labels[:, 0]]
            single = touched.sum(axis=1) == 1
            values = np.array([pressures[name] for name in ports.names] or [np.nan])
            of_region = np.where(
                single, values[np.argmax(touched, axis=1)] if touched.size else 0, np.nan
            )
            self.pocket_pressure[keep] = of_region[home]
            chosen = active[home]
        else:
            chosen = np.zeros(0, dtype=bool)
        self.isolated_faces = int((~chosen).sum())
        used = active[region] if count else np.zeros(0, dtype=bool)
        renumber = np.cumsum(used) - 1
        inside = used[ports.dof] if ports.dof.size else np.zeros(0, dtype=bool)
        self.ports = _Ports(
            ports.names,
            renumber[ports.dof[inside]],
            ports.tag[inside],
            ports.area[inside],
            ports.width[inside],
            ports.pressure[inside],
        )
        self.size = int(used.sum())
        self.face_count = len(faces)
        self.face = keep[chosen]
        self.parent = parent
        self.dof = renumber[labels[chosen]]
        self.gap_corner = gap[self.face]
        self.corner_points = points[self.face]
        self._integration(points[self.face], self.gap_corner)
        self.all_area = 0.5 * np.linalg.norm(
            np.cross(points[:, 2] - points[:, 0], points[:, 3] - points[:, 1]), axis=1
        )
        self._neighbours(points[self.face], sides, chosen)
        self.junction_sides = int(chosen[crowded // 4].sum())
        # folds: two unknowns per end of the side, and the gas that crosses near it
        inside = used[fold_a] if count else np.zeros(0, dtype=bool)
        folds = folds.pick(inside)
        self.folds = folds
        self.fold_dof = np.stack((renumber[fold_a[inside]], renumber[fold_b[inside]]), axis=1)
        place = np.cumsum(chosen) - 1
        self.fold_face = place[folds.corner // 4]
        self.fold_gap = gap[keep].ravel()[folds.corner]
        far = gap[keep].ravel()[folds.other]
        self.fold_gap = 0.75 * self.fold_gap + 0.25 * far  # middle of this half of the side
        ends = points[keep].reshape(-1, 3)
        self.fold_width = 0.5 * np.linalg.norm(
            ends[folds.corner[:, 0]] - ends[folds.other[:, 0]], axis=1
        )
        rows, sign = np.arange(len(folds.turn)), np.ones(len(folds.turn))
        self.fold_drop = csr_matrix(  # first unknown minus second
            (
                np.concatenate((sign, -sign)),
                (np.concatenate((rows, rows)), self.fold_dof.T.ravel()),
            ),
            shape=(len(rows), self.size),
        )

    # ---------------------------------------------------------------- unknowns
    @staticmethod
    def _turns(points: np.ndarray):
        """Function: degrees by which gas that crosses a side shared by two faces turns."""

        after = np.roll(points, -1, axis=1)
        normal = np.cross(points[:, 2] - points[:, 0], points[:, 3] - points[:, 1])
        out = np.cross(after - points, normal[:, None])
        middle = 0.5 * (points + after) - points.mean(axis=1)[:, None]
        out *= np.sign(np.sum(out * middle, axis=2))[..., None]
        out /= np.maximum(np.linalg.norm(out, axis=2), 1.0e-300)[..., None]
        out = out.reshape(-1, 3)

        def turn(one: np.ndarray, two: np.ndarray) -> np.ndarray:
            sine = np.linalg.norm(np.cross(out[one], out[two]), axis=1)
            return np.degrees(np.arctan2(sine, -np.sum(out[one] * out[two], axis=1)))

        return turn

    @staticmethod
    def _unknowns(faces: np.ndarray, gap: np.ndarray, turn=None, opening=()):
        total = 4 * len(faces)
        corner = np.arange(total).reshape(-1, 4)
        following = np.roll(np.arange(4), -1)
        start, stop = faces.ravel(), faces[:, following].ravel()
        same = start == stop
        open_side = (np.maximum(gap, gap[:, following]) > 0.0).ravel() & ~same
        side = np.flatnonzero(open_side)
        low, high = np.minimum(start, stop)[side], np.maximum(start, stop)[side]
        order = np.lexsort((high, low))
        side, low, high = side[order], low[order], high[order]
        joined = np.flatnonzero((low[1:] == low[:-1]) & (high[1:] == high[:-1]))
        one, two = side[joined], side[joined + 1]
        end = corner[:, following].ravel()
        aligned = start[one] == start[two]
        # sides shared by exactly two faces
        starts = np.r_[True, (low[1:] != low[:-1]) | (high[1:] != high[:-1])] if len(side) else []
        group = np.cumsum(starts) - 1 if len(side) else np.zeros(0, dtype=int)
        pair = np.bincount(group)[group[joined]] == 2 if joined.size else np.zeros(0, dtype=bool)
        crowded = side[np.bincount(group)[group] > 2] if len(side) else side
        angle = np.zeros(len(one))
        if turn is not None and pair.any():
            angle[pair] = turn(one[pair], two[pair])
        folded = angle > SMALLEST_TURN
        first, last = np.where(aligned, two, end[two]), np.where(aligned, end[two], two)
        # A fold that ends at an opening has one unknown there, the outside pressure: gas
        # leaves along the fold, and could otherwise go in on one side and out on the other.
        near = ~folded | np.isin(start[one], opening)
        far = ~folded | np.isin(stop[one], opening)
        rows = np.concatenate((one[near], end[one][far], np.flatnonzero(same)))
        cols = np.concatenate((first[near], last[far], end[same]))
        folds = _Folds(
            np.concatenate(
                (np.stack((one, first), axis=1)[folded], np.stack((end[one], last), axis=1)[folded])
            ),
            np.concatenate(
                (np.stack((end[one], last), axis=1)[folded], np.stack((one, first), axis=1)[folded])
            ),
            np.tile(angle[folded], 2),
        )
        count, labels = connected_components(
            coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(total, total)), directed=False
        )
        return labels.reshape(-1, 4), count, (one[pair], two[pair]), folds, crowded

    @staticmethod
    def _find_ports(points, gap, faces, keep, labels, split, network, pressures) -> _Ports:
        names = list(network.edge_tags)
        following = np.roll(np.arange(4), -1)
        span = int(faces.max()) + 1
        ends = np.stack((faces[keep], faces[keep][:, following]), axis=2)
        side_key = (ends.min(axis=2) * span + ends.max(axis=2)).ravel()
        length = np.linalg.norm(points[keep][:, following] - points[keep], axis=2).ravel()
        first_gap, last_gap = gap[keep].ravel(), gap[keep][:, following].ravel()
        first, last = labels.ravel(), labels[:, following].ravel()
        dofs, tags, areas, widths = [], [], [], []
        for index, name in enumerate(names):
            tagged = np.sort(split(network.edge_tags[name]).reshape(-1, 2), axis=1)
            side = np.flatnonzero(np.isin(side_key, tagged[:, 0] * span + tagged[:, 1]))
            side = side[np.maximum(first_gap[side], last_gap[side]) > 0.0]
            here = np.concatenate((first[side], last[side]))
            section = np.concatenate(
                (
                    length[side] * (first_gap[side] / 3.0 + last_gap[side] / 6.0),
                    length[side] * (first_gap[side] / 6.0 + last_gap[side] / 3.0),
                )
            )
            unique, inverse = np.unique(here, return_inverse=True)
            dofs.append(unique)
            tags.append(np.full(len(unique), index))
            areas.append(np.bincount(inverse, section, minlength=len(unique)))
            widths.append(np.bincount(inverse, np.tile(0.5 * length[side], 2), len(unique)))
        if not names:
            empty = np.zeros(0)
            return _Ports([], empty.astype(int), empty.astype(int), empty, empty, empty)
        dof, tag = np.concatenate(dofs), np.concatenate(tags)
        area, width = np.concatenate(areas), np.concatenate(widths)
        if len(np.unique(dof)) != len(dof):
            raise ValueError(
                "network flow: two openings (inlet, outlet or holes) share a vertex; "
                "leave at least one face side between them."
            )
        pressure = np.array([pressures[name] for name in names])[tag]
        return _Ports(names, dof, tag, area, width, pressure)

    # ---------------------------------------------------------------- geometry
    def _integration(self, points: np.ndarray, gap: np.ndarray) -> None:
        d_xi = np.einsum("gc,mcd->mgd", _D_XI, points)
        d_et = np.einsum("gc,mcd->mgd", _D_ET, points)
        normal = np.cross(d_xi, d_et)
        self.weight = np.linalg.norm(normal, axis=2)
        length = np.linalg.norm(d_xi, axis=2)
        one = d_xi / length[..., None]
        two = np.cross(normal / self.weight[..., None], one)
        along, across = np.sum(d_et * one, axis=2), np.sum(d_et * two, axis=2)
        # gradient in the local orthonormal frame (one, two)
        grad_one = _D_XI[None] / length[..., None]
        grad_two = (_D_ET[None] - along[..., None] * grad_one) / across[..., None]
        self.grad = np.stack((grad_one, grad_two), axis=2)  # (face, point, 2, corner)
        self.frame = np.stack((one, two), axis=2)
        self.gap = gap @ _SHAPE.T
        self.area = self.weight.sum(axis=1)
        mean = normal.sum(axis=1)
        self.normal = mean / np.linalg.norm(mean, axis=1)[:, None]

    def _neighbours(self, points: np.ndarray, sides, chosen: np.ndarray) -> None:
        one, two = sides
        place = np.cumsum(chosen) - 1
        good = chosen[one // 4] & chosen[two // 4] if len(one) else np.zeros(0, dtype=bool)
        one, two = one[good], two[good]
        first = np.concatenate((one, two))
        second = np.concatenate((two, one))
        self.pair_face, side = place[first // 4], first % 4
        self.pair_other = place[second // 4]
        self.pair_edge = points[self.pair_face, (side + 1) % 4] - points[self.pair_face, side]
        self._curl_correction(points, side)

    def _curl_correction(self, points: np.ndarray, side: np.ndarray) -> None:
        """What makes the curl exact for a linear velocity on flat triangles with an even gap.

        A face velocity belongs to the centre of the face.  The line between two
        centres need not cross their common side in the middle, and a wall has a centre
        on one side only.  The missing distance times the velocity gradient, fitted to
        the neighbours, corrects the value on every side.
        """

        count = len(points)
        face, other, edge = self.pair_face, self.pair_other, self.pair_edge
        spokes = points - points[:, :1]
        half = np.linalg.norm(np.cross(spokes[:, 1:3], spokes[:, 2:4]), axis=2)
        middle = (spokes[:, 1:3] + spokes[:, 2:4]) / 3.0
        centre = np.sum(half[..., None] * middle, axis=1) / half.sum(axis=1)[:, None]
        centre += points[:, 0]
        plane = self.frame[:, 0, 0]
        plane = np.stack((plane, np.cross(self.normal, plane)), axis=1)
        # from centre to centre, with the neighbour folded flat around the common side
        along = edge / np.linalg.norm(edge, axis=1)[:, None]
        outward = np.cross(along, self.normal[face])
        base = points[face, side]
        near = np.sum((base - centre[face]) * outward, axis=1)
        beyond = centre[other] - base
        far = np.linalg.norm(np.cross(beyond, along), axis=1)
        near = np.clip(near, 1.0e-3 * far, None)
        self.pair_weight = near / (near + far)  # of the neighbour, where the line crosses
        ahead = np.sum((centre[other] - centre[face]) * along, axis=1)
        reach = ahead[:, None] * along + (near + far)[:, None] * outward
        reach = np.einsum("pid,pd->pi", plane[face], reach)
        moment = np.zeros((count, 2, 2))
        np.add.at(moment, face, reach[:, :, None] * reach[:, None, :])
        inverse = np.linalg.pinv(moment, rcond=1.0e-2, hermitian=True)
        slope = np.einsum("pij,pj->pi", inverse[face], reach)
        # every side: from the point that is used to the middle of the side
        after = np.roll(points, -1, axis=1)
        missing = np.einsum("mid,msd->msi", plane, 0.5 * (points + after) - centre[:, None])
        missing[face, side] -= self.pair_weight[:, None] * reach
        # The velocity is close to linear only where the gap is nearly even (beside a
        # contact it falls to zero within a face), and slivers would extrapolate far.  There
        # the correction makes the iteration unstable: fade it out, to nothing where the gap
        # around the face varies by more than 10 %.
        low, high = self.gap_corner.min(axis=1), self.gap_corner.max(axis=1)
        lowest, highest = low.copy(), high.copy()
        np.minimum.at(lowest, face, low[other])
        np.maximum.at(highest, face, high[other])
        trust = np.clip(10.0 * lowest / highest - 9.0, 0.0, 1.0)
        far_off = np.zeros(count)
        np.maximum.at(far_off, face, np.abs(np.einsum("psi,pi->ps", missing[face], slope)).max(axis=1))
        trust /= np.maximum(0.5 * far_off, 1.0)
        # In a four-sided face the centre lies opposite the middle of the sides: no need.
        length = np.linalg.norm(after - points, axis=2)
        trust[length.min(axis=1) > 1.0e-9 * length.max(axis=1)] = 0.0
        missing *= trust[:, None, None]
        turn = np.einsum("msd,msi->mdi", after - points, missing) / self.area[:, None, None]
        self.pair_shift = np.einsum("pdi,pi->pd", turn[face], slope)
        # a face with a single neighbour has no gradient of its own: use the neighbour's
        single = np.bincount(face, minlength=count)[face] == 1
        source = np.arange(count)
        source[face[single]] = other[single]
        self.curl_source = csr_matrix(
            (np.ones(count), (np.arange(count), source)), shape=(count, count)
        )

    def curl(self, velocity: np.ndarray, upwind: float) -> csr_matrix:
        """Matrix that turns the stacked face velocities (3 per face) into their curl.

        The curl is about each face's own normal.  Only the velocity component along
        a shared edge is compared, which needs no transport of vectors across a fold.
        ``upwind`` = 0 interpolates between the two faces (second order), 1 takes the
        difference on the side the gas comes from (more stable, first order).
        """

        outward = np.cross(self.pair_edge, self.normal[self.pair_face])
        flow = np.sum(
            0.5 * (velocity[self.pair_other] + velocity[self.pair_face]) * outward, axis=1
        )
        size = np.linalg.norm(outward, axis=1) * np.linalg.norm(
            velocity[self.pair_face] + velocity[self.pair_other], axis=1
        )
        lean = np.divide(2.0 * flow, size, out=np.zeros_like(flow), where=size > 0.0)
        weight = (1.0 - upwind) * self.pair_weight + upwind * 0.5 * (1.0 - lean)
        value = (weight / self.area[self.pair_face])[:, None] * self.pair_edge + self.pair_shift
        rows = np.repeat(self.pair_face, 3)
        axis = np.tile(np.arange(3), len(self.pair_face))
        shape = (len(self.area), 3 * len(self.area))
        other = coo_matrix(
            (value.ravel(), (rows, 3 * np.repeat(self.pair_other, 3) + axis)), shape=shape
        )
        own = coo_matrix((value.ravel(), (rows, 3 * rows + axis)), shape=shape)
        return (self.curl_source @ (other - own).tocsr()).tocsr()


# --------------------------------------------------------------------------- laws
class _Gas:
    def __init__(self, options: NetworkFlowSettings) -> None:
        self.rt = options.gas_constant * options.temperature
        self.mu = options.dynamic_viscosity
        self.options = options
        self.friction_factor = 1.0  # raised at the start of the solution path only
        self.turning = 0.0  # share of the turning term that is active

    def section(self, drive, p0, p0_up, gap, profile, omega, guess):
        """Mass flux of one point for a potential gradient ``drive = |grad P|``.

        Returns flux, turning angle and Mach number ``M`` with their derivatives with
        respect to ``ln drive``, ``ln p0``, ``ln p0_up`` and ``omega``, and what else
        depends on ``M``.  The balance is ``flux * |a + i b| = drive`` with friction
        ``a`` and the turning term ``b``; its left side always grows with ``M``.
        """

        viscous = 12.0 * self.mu * self.friction_factor / gap**3
        turning = self.turning * p0 / self.rt * omega / gap
        scale = p0 * gap / math.sqrt(self.rt)

        def closure(mach, where=slice(None)):
            part = profile if isinstance(where, slice) else profile.pick(where)
            head, rate = part.head(mach)
            extra, extra_slope = part.friction(mach)
            beta, beta_slope = part.coefficient(mach)
            a = viscous[where] * extra * np.exp(2.0 * head)
            b = turning[where] * beta * np.exp(head)
            return head, rate, a, b, extra_slope, beta_slope

        def balance(flux, a, b):
            phi, growth, _ = friction_ratio(2.0 * flux / self.mu)
            return a * phi, growth, np.hypot(a * phi, b)

        end = profile.limit
        head, rate, a, b, extra_slope, beta_slope = closure(end)
        flux = scale * end * np.exp(-head)
        beyond = flux * balance(flux, a, b)[2] <= drive
        mach = np.where(beyond, end, np.minimum(guess, end))

        # subsonic points: Newton on ln M, kept inside a shrinking bracket
        inner = ~beyond
        if inner.any():
            now, size_of, target = np.log(mach[inner]), scale[inner], np.log(drive[inner])
            low, high = np.full_like(now, -np.inf), np.log(end[inner])
            for _ in range(100):
                value = np.exp(now)
                head, rate, a, b, extra_slope, beta_slope = closure(value, inner)
                value = size_of * value * np.exp(-head)
                a, growth, size = balance(value, a, b)
                miss = np.log(value * size) - target
                still = np.abs(miss) > 4.0e-14
                if not still.any():
                    break
                share = (a / size) ** 2
                slope = (1.0 - rate) * (1.0 + share * growth) + share * (extra_slope + 2.0 * rate)
                slope += (1.0 - share) * (rate + beta_slope)
                low, high = np.where(miss < 0.0, now, low), np.where(miss > 0.0, now, high)
                step = now - miss / slope
                middle = np.where(np.isfinite(low), 0.5 * (low + high), high - 5.0)
                step = np.where((step > low) & (step < high), step, middle)
                now = np.where(still, step, now)
            mach[inner] = np.exp(now)

        head, rate, a, b, extra_slope, beta_slope = closure(mach)
        flux = scale * mach * np.exp(-head)
        # past the limit of the local total pressure the friction law goes on with the
        # choked profile, up to the flux that the upstream total pressure can feed
        limit = p0_up * gap / math.sqrt(self.rt) * end * np.exp(-profile.limit_head)
        if beyond.any():
            value, top, goal = flux[beyond], limit[beyond], drive[beyond]
            for _ in range(60):
                friction, growth, size = balance(value, a[beyond], b[beyond])
                step = np.log(goal / (value * size)) / (1.0 + (friction / size) ** 2 * growth)
                new = np.minimum(value * np.exp(step), top)
                done = np.abs(new / value - 1.0).max() < 1.0e-14
                value = new
                if done:
                    break
            flux[beyond] = value
        a, growth, size = balance(flux, a, b)
        share_a, share_b = (a / size) ** 2, (b / size) ** 2
        capped = beyond & (flux >= limit * (1.0 - 1.0e-14))
        slope = np.where(
            beyond,
            1.0 + share_a * growth,
            (1.0 - rate) * (1.0 + share_a * growth)
            + share_a * (extra_slope + 2.0 * rate)
            + share_b * (rate + beta_slope),
        )
        m_drive = np.where(beyond, 0.0, 1.0 / slope)
        flux_drive = np.where(capped, 0.0, np.where(beyond, 1.0, 1.0 - rate) / slope)
        load = np.where(beyond, share_b, 1.0 + share_a * growth + share_b)
        m_p0 = np.where(beyond, 0.0, -load / slope)
        flux_p0 = np.where(
            capped, 0.0, np.where(beyond, -load / slope, 1.0 - (1.0 - rate) * load / slope)
        )
        flux_up = np.where(capped, 1.0, 0.0)
        mix = a * b / size**2
        tilt = rate + extra_slope - beta_slope
        angle = np.arctan2(b, a)
        angle_drive = -mix * (growth * flux_drive + tilt * m_drive)
        angle_p0 = mix * (1.0 - growth * flux_p0 - tilt * m_p0)
        angle_up = -mix * growth * flux_up
        # per unit of omega (not logarithmic, omega may vanish)
        beta, _ = profile.coefficient(mach)
        arm = self.turning * beta * p0 / self.rt / gap * np.exp(head) / size**2
        m_omega = np.where(beyond, 0.0, -b * arm / slope)
        flux_omega = np.where(
            capped, 0.0, np.where(beyond, -b * arm / slope, (1.0 - rate) * m_omega)
        )
        angle_omega = a * arm - mix * (growth * flux_omega + tilt * m_omega)
        return (
            (flux, flux_drive, flux_p0, flux_up, flux_omega),
            (angle, angle_drive, angle_p0, angle_up, angle_omega),
            (mach, m_drive, m_p0, m_omega),
            (head, rate, beyond),
        )

    def port(self, ports: _Ports, flow: np.ndarray, profile: _Profile, reference: float):
        """Total-pressure potential (minus ``reference``) in the openings.

        ``flow`` is positive into the crack.  Returns the potential, its derivative
        with respect to ``flow`` and ``ln(outside pressure)``, ``M`` and the nodes
        where the gas leaves at the choking limit.
        """

        options = self.options
        base = ports.pressure**2 / (2.0 * self.rt)
        # M that the flow would have at the outside pressure
        apparent = np.abs(flow) * math.sqrt(self.rt) / (ports.area * ports.pressure)
        entering = flow > 0.0
        end, end_head = profile.limit, profile.limit_head
        # --- leaving gas: p0 = p exp(K B) up to the choked section, then p0 ~ flow
        lost = options.exit_loss
        mach = _invert(apparent, profile, 1.0 - lost, 0.0, end)
        head, rate = profile.head(mach)
        sonic = ~entering & (apparent >= end * np.exp(-(1.0 - lost) * end_head))
        with np.errstate(divide="ignore"):
            choked = end_head + np.log(np.maximum(apparent / end, 1.0e-300))
        log_p0 = np.where(sonic, choked, lost * head)
        slope = np.where(sonic, 1.0, lost * rate / np.maximum(1.0 - (1.0 - lost) * rate, 1.0e-6))
        excess, by_log_flow = np.expm1(2.0 * log_p0), 2.0 * np.exp(2.0 * log_p0) * slope
        mach = np.where(sonic, end, mach)
        # --- entering gas
        if options.inlet_condition == "static":
            excess_in = np.zeros_like(apparent)  # the head is added by ``static_head``
            slope_in = np.zeros_like(apparent)
            mach_in = np.minimum(apparent, end)
        else:
            loss = options.entrance_loss
            top = end
            for _ in range(60):  # the entrance itself passes no more than this
                fall = profile.head(top)[1] + loss * top**2
                top = np.minimum(top * np.sqrt(np.minimum(0.98 / fall, 1.0)), end)
            most = top * np.exp(-profile.head(top)[0] - 0.5 * loss * top**2)
            mach_in = _invert(np.minimum(apparent, most), profile, 1.0, loss, top)
            fall = profile.head(mach_in)[1] + loss * mach_in**2
            excess_in = np.expm1(-loss * mach_in**2)
            slope_in = -2.0 * loss * mach_in**2 * (1.0 + excess_in) / (1.0 - fall)
            past = apparent > most
            excess_in = np.where(past, excess_in + slope_in * (apparent / most - 1.0), excess_in)
            slope_in = np.where(past, slope_in * apparent / most, slope_in)
        excess = np.where(entering, excess_in, excess)
        by_log_flow = np.where(entering, slope_in, by_log_flow)
        with np.errstate(divide="ignore", invalid="ignore"):
            by_flow = np.where(flow != 0.0, base * by_log_flow / flow, 0.0)
        by_log_pressure = base * (2.0 * (1.0 + excess) - by_log_flow)
        value = (base - reference) + base * excess
        return value, by_flow, by_log_pressure, np.where(entering, mach_in, mach), sonic

    def static_head(self, ports: _Ports, flow: np.ndarray, profile: _Profile):
        """Dynamic head that a static inlet pressure adds to the total pressure.

        One value per opening, the flow-weighted mean over its entering nodes, as a
        potential.  (A head node by node would let the total pressure vary along the
        opening, which is a shear flow entering from outside.)  Also returns its
        derivatives with respect to the node flows.
        """

        count = len(ports.names)
        if self.options.inlet_condition != "static":
            return np.zeros(count), np.zeros(len(flow))
        apparent = np.abs(flow) * math.sqrt(self.rt) / (ports.area * ports.pressure)
        double, rate = (2.0 * part for part in profile.head(apparent))
        entering = np.maximum(flow, 0.0)
        total = np.bincount(ports.tag, entering, minlength=count)
        safe = np.where(total > 0.0, total, 1.0)
        mean = np.bincount(ports.tag, entering * double, minlength=count) / safe
        base = np.zeros(count)
        base[ports.tag] = ports.pressure**2 / (2.0 * self.rt)
        most = np.zeros(count)
        np.maximum.at(most, ports.tag, 2.0 * profile.limit_head)
        # a sonic or faster inlet is excluded by a steep fall of the head
        inside = np.minimum(mean, most)
        head = base * (np.expm1(inside) - 50.0 * np.maximum(mean - most, 0.0))
        factor = base * np.where(mean < most, np.exp(inside), -50.0)
        by_flow = factor[ports.tag] * (double + rate - mean[ports.tag]) / safe[ports.tag]
        return head, np.where(flow > 0.0, by_flow, 0.0)


def _invert(value: np.ndarray, profile: _Profile, k: float, loss: float, top: np.ndarray):
    """Smaller root ``M`` of ``M exp(-k B - loss M^2 / 2) = value``, at most ``top``."""

    mach = np.minimum(value, top)
    if k == 0.0 and loss == 0.0:
        return mach
    for _ in range(60):  # monotone from below
        head, rate = profile.head(mach)
        now = mach * np.exp(-k * head - 0.5 * loss * mach**2)
        fall = np.maximum(1.0 - k * rate - loss * mach**2, 1.0e-6)
        new = np.clip(mach * (1.0 + (value / np.maximum(now, 1.0e-300) - 1.0) / fall), mach, top)
        if np.abs(new - mach).max(initial=0.0) < 1.0e-15:
            break
        mach = new
    return mach


# --------------------------------------------------------------------------- solver
def _factorise(matrix: csc_matrix, pivoting: float = 0.01):
    """Sparse LU with an ordering for the symmetric pattern of these systems."""

    return splu(
        matrix.tocsc(),
        permc_spec="MMD_AT_PLUS_A",
        diag_pivot_thresh=pivoting,
        options={"SymmetricMode": True},
    )


class _Solver:
    """Newton solver.  Unknowns: ``P - reference`` at the nodes, one static head per
    opening, the curl of the velocity on every face, and the mass flow across every half
    of a fold."""

    def __init__(self, mesh: _Mesh, options: NetworkFlowSettings) -> None:
        self.mesh, self.options = mesh, options
        self.gas = _Gas(options)
        ports = mesh.ports
        self.base = ports.pressure**2 / (2.0 * self.gas.rt)
        self.reference = float(self.base.min())
        self.range = float(self.base.max() - self.reference)
        fixed = options.momentum_coefficient
        shape = mesh.gap.shape
        weight, beta = (1.0, 1.0) if fixed is None else (0.0, float(fixed))
        count = len(ports.dof)
        plain = fixed is not None
        self.profile = _Profile(np.full(shape, weight), np.full(shape, beta), plain)
        self.port_profile = _Profile(np.full(count, weight), np.full(count, beta), plain)
        self.speed = np.full(shape, 1.0e-3)
        self.rows = np.repeat(mesh.dof, 4, axis=1).ravel()
        self.cols = np.tile(mesh.dof, (1, 4)).ravel()
        self.is_port = np.zeros(mesh.size, dtype=bool)
        self.is_port[ports.dof] = True
        self.nodes = slice(0, mesh.size)
        self.heads = slice(mesh.size, mesh.size + len(ports.names))
        self.curls = slice(self.heads.stop, self.heads.stop + shape[0])
        self.pivoting = 1.0e-8 if len(mesh.folds.turn) else 0.01
        self.crossing = np.zeros(len(mesh.folds.turn))  # of the solution
        self.crossings = slice(self.curls.stop, self.curls.stop + len(mesh.folds.turn))
        self.fold_scale = np.mean(mesh.fold_gap**-2.0, axis=1)
        self.curl = csr_matrix((shape[0], 3 * shape[0]))
        self.curl_scale = np.zeros(shape[0])
        self.upwind = 0.0

    def _matrix(self, element: np.ndarray) -> csr_matrix:
        size = self.mesh.size
        return coo_matrix((element.ravel(), (self.rows, self.cols)), shape=(size, size)).tocsr()

    # ---------------------------------------------------------------- start
    def creeping(self) -> np.ndarray:
        """Cubic-law solution."""

        mesh = self.mesh
        conductivity = mesh.weight * mesh.gap**3 / (12.0 * self.gas.mu)
        matrix = self._matrix(
            np.einsum("mg,mgdi,mgdj->mij", conductivity, mesh.grad, mesh.grad, optimize=True)
        )
        self.diagonal = matrix.diagonal()
        # Where folds cross, gas could circle around the point at no first-order cost.  A
        # resistance far below that of a face makes the flow there unique.
        size = np.sqrt(mesh.area[mesh.fold_face])
        side = np.sum(size / mesh.fold_gap**3, axis=1)
        self.fold_least = SLIGHT * 12.0 * self.gas.mu * side / mesh.fold_width
        tie = mesh.fold_drop.T @ diags(1.0 / self.fold_least) @ mesh.fold_drop
        matrix = (matrix + tie).tocsr()
        value = np.zeros(self.crossings.stop)
        nodes = value[self.nodes]
        nodes[mesh.ports.dof] = self.base - self.reference
        free = np.flatnonzero(~self.is_port)
        if free.size:
            block = matrix[free]
            scale = 1.0 / np.sqrt(matrix.diagonal()[free])
            inner = diags(scale) @ block[:, free] @ diags(scale)
            rhs = -(block @ nodes) * scale
            nodes[free] = scale * splu(inner.tocsc()).solve(rhs)
        value[self.crossings] = (mesh.fold_drop @ nodes) / self.fold_least
        return value

    def first_friction(self, value: np.ndarray) -> float:
        """Friction multiplier that keeps the cubic-law flow slow and laminar."""

        mesh, gas = self.mesh, self.gas
        gradient = np.einsum("mgdc,mc->mgd", mesh.grad, value[mesh.dof])
        flux = mesh.gap**3 / (12.0 * gas.mu) * np.hypot(gradient[..., 0], gradient[..., 1])
        potential = self.reference + value[mesh.dof] @ _SHAPE.T
        speed = flux * math.sqrt(gas.rt) / (np.sqrt(2.0 * gas.rt * potential) * mesh.gap)
        return max(1.0, float(speed.max()) / 0.1, float(flux.max()) * 2.0 / gas.mu / 1000.0)

    # ---------------------------------------------------------------- equations
    def evaluate(self, value: np.ndarray, derivatives: bool = True):
        """Node inflows and face velocities, on request with their derivatives."""

        mesh, gas = self.mesh, self.gas
        count = len(mesh.area)
        nodal = value[mesh.dof]
        gradient = np.einsum("mgdc,mc->mgd", mesh.grad, nodal)
        drive = np.hypot(gradient[..., 0], gradient[..., 1])
        floor = 1.0e-14 * self.range / math.sqrt(float(mesh.area.sum())) + 1.0e-300
        # a face at rest conducts alike in every direction: any one will do
        gradient[drive < floor] = (floor, 0.0)
        drive = np.maximum(drive, floor)
        direction = gradient / drive[..., None]
        lowest = 1.0e-6 * float(self.base.min())
        potential = np.maximum(self.reference + nodal @ _SHAPE.T, lowest)
        p0 = np.sqrt(2.0 * gas.rt * potential)
        top = np.argmax(nodal, axis=1)
        top_value = np.maximum(self.reference + nodal[np.arange(count), top], lowest)
        p0_up = np.repeat(np.sqrt(2.0 * gas.rt * top_value)[:, None], 4, axis=1)
        omega = np.repeat(value[self.curls][:, None], 4, axis=1)
        flux, angle, speed, (head, rate, choked) = gas.section(
            drive, p0, p0_up, mesh.gap, self.profile, omega, self.speed
        )
        t = speed[0]
        self.speed = np.maximum(t, 1.0e-12)
        cos, sin = np.cos(angle[0]), np.sin(angle[0])
        x, y = direction[..., 0], direction[..., 1]
        # the flux points down the gradient, turned by -angle
        turned = np.stack((cos * x + sin * y, cos * y - sin * x), axis=2)
        vector = -flux[0][..., None] * turned
        local = -np.einsum("mg,mgdi,mgd->mi", mesh.weight, mesh.grad, vector, optimize=True)
        inflow = np.bincount(mesh.dof.ravel(), local.ravel(), minlength=mesh.size)
        inflow += mesh.fold_drop.T @ value[self.crossings]

        share = mesh.weight / mesh.area[:, None]
        pressure = p0 * np.exp(-head)
        mean_pressure = np.sum(share * pressure, axis=1)
        mean_flux = np.einsum("mg,mgd,mgdk->mk", share, vector, mesh.frame, optimize=True)
        to_speed = gas.rt / (mean_pressure * np.sum(share * mesh.gap, axis=1))
        velocity = mean_flux * to_speed[:, None]
        self.state = (t, flux[0], mean_pressure, mean_flux, velocity, choked)
        if not derivatives:
            return inflow, velocity, None

        sideways = np.stack((sin * x - cos * y, sin * y + cos * x), axis=2)
        along = np.einsum("mgd,mgdj->mgj", direction, mesh.grad) / drive[..., None]
        normal = np.stack((-y, x), axis=2)
        across = np.einsum("mgd,mgdj->mgj", normal, mesh.grad) / drive[..., None]
        by_p0 = _SHAPE[None] / (2.0 * potential[..., None])
        by_up = np.zeros((count, 1, 4))
        by_up[np.arange(count), 0, top] = 1.0 / (2.0 * top_value)
        none = np.zeros((count, 4, 1))

        # columns: the four corner potentials, then the curl of the face
        def chain(parts, last):
            columns = parts[0][..., None] * along + parts[1][..., None] * by_p0
            if len(parts) == 3:
                columns = columns + parts[2][..., None] * by_up
            return np.concatenate((columns, last[..., None]), axis=2)

        d_flux = chain(flux[1:4], flux[4])
        d_turn = np.concatenate((across, none), axis=2) - chain(angle[1:4], angle[4])
        d_vector = -flux[0][..., None, None] * (
            turned[..., None] * d_flux[:, :, None, :] + sideways[..., None] * d_turn[:, :, None, :]
        )
        element = -np.einsum("mg,mgdi,mgdj->mij", mesh.weight, mesh.grad, d_vector, optimize=True)
        d_pressure = pressure[..., None] * (
            np.concatenate((by_p0 + 0.0 * along, none), axis=2)
            - rate[..., None] * chain(speed[1:3], speed[3])
        )
        d_mean = np.einsum("mg,mgj->mj", share, d_pressure) / mean_pressure[:, None]
        d_velocity = np.einsum("mg,mgdj,mgdk->mkj", share, d_vector, mesh.frame, optimize=True)
        d_velocity = d_velocity * to_speed[:, None, None] - velocity[:, :, None] * d_mean[:, None]

        faces = np.arange(count)
        by_nodes = self._matrix(element[:, :, :4])
        by_curl = coo_matrix(
            (element[:, :, 4].ravel(), (mesh.dof.ravel(), np.repeat(faces, 4))),
            shape=(mesh.size, count),
        ).tocsr()
        rows = np.arange(3 * count).reshape(count, 3)
        speed_by_nodes = coo_matrix(
            (
                d_velocity[:, :, :4].ravel(),
                (np.repeat(rows, 4), np.tile(mesh.dof, (1, 3)).ravel()),
            ),
            shape=(3 * count, mesh.size),
        ).tocsr()
        speed_by_curl = coo_matrix(
            (d_velocity[:, :, 4].ravel(), (rows.ravel(), np.repeat(faces, 3))),
            shape=(3 * count, count),
        ).tocsr()
        return inflow, velocity, (by_nodes, by_curl, speed_by_nodes, speed_by_curl)

    def fold_loss(self, crossing: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Fall of ``P`` across the folds and its derivative.

        ``dp = K rho V^2 / 2`` with the flow ``q`` per width across the fold is a fall of
        ``ln p0`` by ``K M^2 / 2``, hence of ``P`` by ``K q^2 / (2 h^2)`` when the gas is slow.
        Below the table (Re_h = 10) the flow creeps: the loss is linear in ``q``.
        """

        mesh, mu = self.mesh, self.gas.mu
        if not crossing.size:
            return np.zeros(0), np.zeros(0)
        flux = np.maximum(np.abs(crossing) / mesh.fold_width, SLOWEST_FOLD * mu)
        creeping = flux == SLOWEST_FOLD * mu
        step = 1.0e-4
        loss, more, less = bend_loss_coefficient(
            mesh.folds.turn, flux / mu * np.exp(step * np.array([[0.0], [1.0], [-1.0]]))
        )
        size = 0.5 * self.fold_scale * flux
        fall = loss * size * crossing / mesh.fold_width + self.fold_least * crossing
        slope = np.where(creeping, loss, 2.0 * loss + (more - less) / (2.0 * step))
        slope *= size / mesh.fold_width
        return fall, slope + self.fold_least

    def residual(self, value: np.ndarray, inflow: np.ndarray, velocity: np.ndarray):
        """Scaled residual (order one at the start) and the port derivatives."""

        ports = self.mesh.ports
        flow = inflow[ports.dof]
        port = self.gas.port(ports, flow, self.port_profile, self.reference)
        head, slope = self.gas.static_head(ports, flow, self.port_profile)
        entering = flow > 0.0
        nodes = inflow / self.diagonal
        shared = np.where(entering, value[self.heads][ports.tag], 0.0)
        nodes[ports.dof] = value[ports.dof] - port[0] - shared
        curl = (value[self.curls] - self.curl @ velocity.ravel()) * self.curl_scale
        fall, by_crossing = self.fold_loss(value[self.crossings])
        folds = (self.mesh.fold_drop @ value[self.nodes] - fall) / self.range
        out = (nodes / self.range, (value[self.heads] - head) / self.range, curl, folds)
        return np.concatenate(out), (*port, slope, entering, by_crossing)

    def system(self, parts, port) -> csc_matrix:
        """Derivative of the residual."""

        by_nodes, by_curl, speed_by_nodes, speed_by_curl = parts
        ports, size = self.mesh.ports, self.mesh.size
        count = len(ports.names)
        factor = 1.0 / self.diagonal
        factor[ports.dof] = -port[1]
        unit = np.zeros(size)
        unit[ports.dof] = 1.0
        slope, entering = port[5], port[6]
        shared = coo_matrix((-1.0 * entering, (ports.dof, ports.tag)), shape=(size, count))
        gather = coo_matrix((-slope, (ports.tag, ports.dof)), shape=(count, size)).tocsr()
        scale = 1.0 / self.range
        weight = diags(self.curl_scale)
        crossing = self.mesh.fold_drop.T
        return bmat(
            [
                [
                    scale * (diags(factor) @ by_nodes + diags(unit)),
                    scale * shared,
                    scale * (diags(factor) @ by_curl),
                    scale * (diags(factor) @ crossing),
                ],
                [
                    scale * (gather @ by_nodes),
                    scale * identity(count),
                    scale * (gather @ by_curl),
                    scale * (gather @ crossing),
                ],
                [
                    -weight @ (self.curl @ speed_by_nodes),
                    None,
                    weight @ (identity(len(self.curl_scale)) - self.curl @ speed_by_curl),
                    None,
                ],
                [scale * self.mesh.fold_drop, None, None, -scale * diags(port[7])],
            ],
            format="csc",
        )

    def solve_linear(self, system: csc_matrix, rhs: np.ndarray) -> np.ndarray:
        """Solution of the linear system; the flows across the folds are eliminated first."""

        rest = self.curls.stop
        if system.shape[0] > rest:
            pivot = system.diagonal()[rest:]
            into = system[:rest, rest:] @ diags(1.0 / pivot)
            drop = system[rest:, :rest]
            answer = self._solve_rest(
                (system[:rest, :rest] - into @ drop).tocsc(), rhs[:rest] - into @ rhs[rest:]
            )
            return np.concatenate((answer, (rhs[rest:] - drop @ answer) / pivot))
        return self._solve_rest(system, rhs)

    def _solve_rest(self, system: csc_matrix, rhs: np.ndarray) -> np.ndarray:
        columns = np.ones(self.curls.stop)
        columns[: self.heads.stop] = self.range
        columns[self.curls] = 1.0 / self.curl_scale
        scaled = system @ diags(columns)
        size = np.asarray(abs(scaled).max(axis=1).todense()).ravel()
        rows = 1.0 / np.where(size > 0.0, size, 1.0)
        matrix, target = (diags(rows) @ scaled).tocsc(), rows * rhs
        # The potentials alone are cheap to factorise and dominate the system: use them
        # as preconditioner, and factorise everything only when that is not enough.
        split = self.curls.start
        first = _factorise(matrix[:split, :split], self.pivoting)
        lower = matrix[split:, :split].tocsr()
        pivot = matrix.diagonal()[split:]
        pivot = np.where(np.abs(pivot) > 0.1, pivot, 1.0)

        def precondition(vector: np.ndarray) -> np.ndarray:
            head = first.solve(vector[:split])
            return np.concatenate((head, (vector[split:] - lower @ head) / pivot))

        if self.gas.turning == 0.0:
            return columns * precondition(target)
        operator = LinearOperator(matrix.shape, precondition, dtype=float)
        answer, failure = gmres(
            matrix,
            target,
            x0=precondition(target),
            rtol=1.0e-9,
            atol=0.0,
            restart=12,
            maxiter=1,
            M=operator,
        )
        if failure or not np.isfinite(answer).all():
            factors = _factorise(matrix, self.pivoting)
            answer = factors.solve(target)
            answer = answer + factors.solve(target - matrix @ answer)
        return columns * answer

    def step(self, value: np.ndarray, residual: np.ndarray, parts, port) -> np.ndarray:
        """Newton step.

        The loss of a fold grows with the square of its flow.  Where a fold carried almost
        nothing its tangent promises far too much flow; the chord of the same law up to the
        predicted drop then takes the place of the tangent.
        """

        change = -self.solve_linear(self.system(parts, port), residual)
        now = value[self.crossings]
        slope = port[7].copy()
        least = SLOWEST_FOLD * self.gas.mu * self.mesh.fold_width
        for _ in range(4):
            jump = np.abs(change[self.crossings])
            wild = np.flatnonzero(jump > 4.0 * np.maximum(np.abs(now), least))
            if not wild.size:
                break
            drop = self.mesh.fold_drop @ (value + change)[self.nodes]
            low, high = np.zeros(len(now)), np.abs(now) + jump
            for _ in range(40):  # flow that costs this drop
                middle = 0.5 * (low + high)
                enough = self.fold_loss(middle)[0] > np.abs(drop)
                low, high = np.where(enough, low, middle), np.where(enough, middle, high)
            target = np.sign(drop) * high
            chord = (drop - self.fold_loss(now)[0]) / np.where(target == now, 1.0, target - now)
            slope[wild] = np.maximum(slope[wild], chord[wild])
            change = -self.solve_linear(self.system(parts, (*port[:7], slope)), residual)
        return change

    # ---------------------------------------------------------------- iteration
    def newton(self, value: np.ndarray, steps: int, tolerance: float):
        """Damped Newton steps with the profile type and the curl weights frozen."""

        inflow, velocity, parts = self.evaluate(value)
        residual, port = self.residual(value, inflow, velocity)
        merit = float(np.linalg.norm(residual))
        used = 0
        while used < steps and np.abs(residual).max() > tolerance:
            used += 1
            change = self.step(value, residual, parts, port)
            best = None
            damping = 1.0
            for _ in range(8):
                trial = value + damping * change
                flow, speed, _ = self.evaluate(trial, derivatives=False)
                size = float(np.linalg.norm(self.residual(trial, flow, speed)[0]))
                if math.isfinite(size) and (best is None or size < best[0]):
                    best = (size, damping)
                if size < (1.0 - 0.1 * damping) * merit or merit < 1.0e-11:
                    break
                damping *= 0.5
            if best is None or best[0] >= merit:
                break
            value = value + best[1] * change
            inflow, velocity, parts = self.evaluate(value)
            residual, port = self.residual(value, inflow, velocity)
            merit = float(np.linalg.norm(residual))
        return value, inflow, parts, residual, port, used

    def closures(self) -> tuple:
        return self.profile, self.port_profile, self.curl, self.curl_scale, self.fold_scale

    def restore(self, saved: tuple) -> None:
        self.profile, self.port_profile, self.curl, self.curl_scale, self.fold_scale = saved

    def _fold_scale(self) -> np.ndarray:
        """``p0^2 / (p h)^2``, half from either side of the fold."""

        mesh = self.mesh
        if not len(mesh.fold_face):
            return np.zeros(0)
        share = mesh.weight / mesh.area[:, None]
        rise = np.sum(share * np.exp(2.0 * self.profile.head(self.state[0])[0]), axis=1)
        return np.mean(rise[mesh.fold_face] / mesh.fold_gap**2, axis=1)

    def _closure_values(self) -> list[np.ndarray]:
        inside, outside = self.profile, self.port_profile
        return [inside.weight, inside.beta, outside.weight, outside.beta, np.log(self.fold_scale)]

    def _step_together(self, before: list[np.ndarray], inflow: np.ndarray) -> None:
        """Replace the closures by Anderson's combination of the last sweeps."""

        mesh, mu = self.mesh, self.gas.mu
        inside = 2.0 * self.state[1] / mu
        outside = 2.0 * np.abs(inflow[mesh.ports.dof]) / mesh.ports.width / mu
        answer = [
            friction_ratio(inside)[2],
            _turbulent_beta(inside),
            friction_ratio(outside)[2],
            _turbulent_beta(outside),
            np.log(self.fold_scale),
        ]
        old = np.concatenate([part.ravel() for part in before])
        shift = np.concatenate([part.ravel() for part in answer]) - old
        self.history = [*self.history[1 - TOGETHER :], (old, shift)]
        new = old + shift
        if len(self.history) > 1:
            # the closures count by the square of the speed at their point
            size = self.state[0].ravel() ** 2
            weight = np.ones(len(old))
            weight[: 2 * len(size)] = np.tile(size, 2)
            values, shifts = (np.diff(np.array(q), axis=0) for q in zip(*self.history, strict=True))
            mix = np.linalg.lstsq((shifts * weight).T, shift * weight, rcond=1.0e-10)[0]
            new -= mix @ (values + shifts)
        cuts = np.cumsum([part.size for part in before])[:-1]
        parts = [q.reshape(p.shape) for p, q in zip(before, np.split(new, cuts), strict=True)]
        w, beta, port_w, port_beta, scale = parts
        self.profile = _Profile(np.clip(w, 0.0, 1.0), np.maximum(beta, 1.0))
        self.port_profile = _Profile(np.clip(port_w, 0.0, 1.0), np.maximum(port_beta, 1.0))
        self.fold_scale = np.exp(scale)

    def update_closures(self, inflow: np.ndarray, fresh=True, together=False) -> float:
        """Refresh the profile and the curl weights; returns the change of the profile.

        In the transition to turbulence the profile and the flow of a point answer each
        other slowly, or back and forth.  Each point therefore takes a secant step from its
        last two changes; ``fresh`` forgets the earlier ones.  Neighbours that answer each
        other as well can keep that going for long: ``together`` takes one secant step
        for all points at once (Anderson's method).
        """

        if fresh:
            self.last_shift, self.history = {}, []
        together = together and self.options.momentum_coefficient is None
        before = self._closure_values() if together else None

        def update(name: str, reynolds: np.ndarray) -> np.ndarray:
            old = getattr(self, name)
            shift = (
                friction_ratio(reynolds)[2] - old.weight,
                _turbulent_beta(reynolds) - old.beta,
            )
            step = np.ones_like(old.weight)
            if name in self.last_shift:
                before, taken = self.last_shift[name]
                fall = before - shift[0]
                good = fall * before > 0.0
                step[good] = np.clip(taken[good] * before[good] / fall[good], 0.1, 10.0)
            self.last_shift[name] = (shift[0], step)
            weight = np.clip(old.weight + step * shift[0], 0.0, 1.0)
            setattr(self, name, _Profile(weight, np.maximum(old.beta + step * shift[1], 1.0)))
            return np.abs(shift[0]) + (1.0 - old.weight) * np.abs(shift[1])

        mesh, gas = self.mesh, self.gas
        change = 0.0
        t, flux, _, _, velocity, _ = self.state
        if self.options.momentum_coefficient is None:
            change = float(np.max(update("profile", 2.0 * flux / gas.mu) * t**2))
            ports = mesh.ports
            update("port_profile", 2.0 * np.abs(inflow[ports.dof]) / ports.width / gas.mu)
        self.fold_scale = self._fold_scale()
        if together:
            self._step_together(before, inflow)
        self.curl = mesh.curl(velocity, self.upwind)
        if gas.turning == 0.0:
            self.curl = 0.0 * self.curl  # the curl is not needed: leave it at zero
        top = float(np.linalg.norm(velocity, axis=1).max())
        self.curl_scale = np.sqrt(mesh.area) / max(top, 1.0e-300)
        return change


def solve_network_flow(
    network: CrackNetwork, settings: NetworkFlowSettings | None = None
) -> NetworkFlowResult:
    """Steady flow through the network; see the module text for the model."""

    started = time.perf_counter()
    options = settings or NetworkFlowSettings()
    options.check()
    network.validate()
    pressures = _opening_pressures(network, options)
    mesh = _Mesh(network, pressures, options)
    warnings: list[str] = []
    if mesh.isolated_faces:
        warnings.append(
            f"{mesh.isolated_faces} open (sub-)face(s) do not lie between two openings and "
            "carry no flow."
        )
    narrow = _narrow_faces(network)
    if narrow:
        warnings.append(
            f"{narrow} face(s) are narrower than their gap: thin-gap averaging does not hold there."
        )
    if mesh.size == 0:
        warnings.append("No open path joins two openings: the mass flow is zero.")
        return _finish(mesh, None, None, options, warnings, True, 0, 0.0, started)

    solver = _Solver(mesh, options)
    if solver.range == 0.0:
        return _finish(mesh, None, None, options, warnings, True, 0, 0.0, started)
    final, iterations, share, effect, problem = _follow_path(solver, options)
    inflow, parts, port = final
    converged = not problem
    if problem:
        warnings.append(f"The solution is NOT converged ({problem}): do not use the numbers.")
    elif share < 1.0 and options.turning == "off":
        warnings.append("The turning term (curl of the velocity) was left out on request.")
    elif share < 1.0:
        kept = f"{100.0 * share:.0f} % of it is included" if share > 0.0 else "it is left out"
        size = "The size of the error this leaves is not known."
        if share >= 0.25 and effect < 0.0:
            size = (
                f"This lowers the flow by {-100.0 * effect:.2g} %; the whole term would lower it "
                f"by up to about {-100.0 * effect / share**2:.2g} %."
            )
        warnings.append(
            "No steady solution was found with the complete turning term (curl of the "
            f"velocity): {kept}. {size}"
        )
    sensitivity = _outlet_sensitivity(solver, inflow, parts, port)
    warnings += _fold_warnings(solver, mesh)
    coarse = _coarse_throats(solver)
    if coarse:
        warnings.append(
            f"{coarse} (sub-)face(s) are too coarse for the throat they contain: the choked "
            "flow is overestimated. Raise the refinement."
        )
    return _finish(
        mesh,
        solver,
        (inflow, port),
        options,
        warnings,
        converged,
        iterations,
        sensitivity,
        started,
        share,
    )


def _fold_warnings(solver: _Solver, mesh: _Mesh) -> list[str]:
    """Where the loss at folds and junctions is outside what its table covers."""

    if not solver.options.bend_losses:
        return []
    mu, texts = solver.gas.mu, []
    crossing = np.abs(solver.crossing) / mesh.fold_width / mu
    turn = mesh.folds.turn
    sharp = (turn > LARGEST_TURN) & (crossing > 10.0)
    if sharp.any():
        texts.append(
            f"Folds of up to {turn[sharp].max():.0f} degrees use the pressure loss of "
            f"{LARGEST_TURN:.0f} degrees, the last one computed."
        )
    fast = (turn > 10.0) & (crossing > FASTEST_FOLD)
    if fast.any():
        texts.append(
            f"Folds are crossed at up to Re_h = {crossing[fast].max():.0f}; the pressure loss "
            f"coefficient is held at its value for Re_h = {FASTEST_FOLD:.0f}."
        )
    size = np.linalg.norm(solver.state[3], axis=1).max() / mu
    if mesh.junction_sides and size > 10.0:
        texts.append(
            "Three or more open faces meet along part of the crack: the pressure loss at a "
            "junction is not modelled there."
        )
    return texts


def _coarse_throats(solver: _Solver) -> int:
    """Faces whose narrowest section, along the flow, could not pass their flow.

    The choking limit is applied at the integration points.  When the gap changes a
    lot within one face the narrowest section lies between them.
    """

    mesh, gas = solver.mesh, solver.gas
    _, _, pressure, flux, _, _ = solver.state
    size = np.linalg.norm(flux, axis=1)
    direction = flux / np.maximum(size, 1.0e-300)[:, None]
    place = np.einsum("mck,mk->mc", mesh.corner_points, direction)
    place = place - place.mean(axis=1, keepdims=True)
    gap = mesh.gap_corner
    # a face without any flow has no direction, hence no extent along the flow
    slope = np.sum(place * gap, axis=1) / np.maximum(np.sum(place**2, axis=1), 1.0e-300)
    narrowest = gap.mean(axis=1) - np.abs(slope) * np.abs(place).max(axis=1)
    profile = solver.profile
    total = pressure * np.exp(profile.head(solver.state[0])[0].max(axis=1))
    most = (profile.limit * np.exp(-profile.limit_head)).max(axis=1)
    limit = total * narrowest * most / math.sqrt(gas.rt)
    touching = gap.min(axis=1) <= 0.0
    return int(np.count_nonzero(~touching & (size > 1.02 * limit)))


def _narrow_faces(network: CrackNetwork) -> int:
    corners = network.vertices[network.faces]
    side = np.linalg.norm(np.roll(corners, -1, axis=1) - corners, axis=2)
    shortest = np.where(side > 0.0, side, np.inf).min(axis=1)
    return int(np.count_nonzero(shortest < network.face_gaps()))


def _settle(solver: _Solver, value: np.ndarray, options: NetworkFlowSettings, limit=math.inf):
    """Newton and closure updates at fixed friction and turning, to convergence."""

    change = drift = error = flow = math.inf
    iterations = 0
    folded = bool(len(solver.mesh.folds.turn))
    # the solution without the turning term must be reached, a share of the term may fail
    needed = limit == math.inf
    for sweep in range(80 if needed else 40):
        # with folds, no more exact than the closures are at this point
        exact = min(1.0e-7, max(1.0e-11, 1.0e-5 * change)) if folded else 1.0e-11
        value, inflow, parts, residual, port, used = solver.newton(value, 12, exact)
        iterations += used
        error = float(np.abs(residual).max())
        latest = float(np.abs(inflow[solver.mesh.ports.dof]).sum())
        drift = abs(latest - flow) / latest if latest > 0.0 else 0.0
        flow = latest
        if error > 1.0e-6 or max(0.01 * change, drift) < options.tolerance or iterations > limit:
            break
        together = needed and sweep >= ONE_BY_ONE
        change = solver.update_closures(inflow, fresh=sweep == 0, together=together)
    value, inflow, parts, residual, port, used = solver.newton(value, 4, 1.0e-15)
    error = float(np.abs(residual).max())
    good = error < 1.0e-9 and max(0.01 * change, drift) < options.tolerance
    note = f"residual {error:.1e}, last change of the flow {drift:.1e}, of the profile {change:.1e}"
    return good, value, (inflow, parts, port), iterations + used, note


def _through_flow(solver: _Solver, inflow: np.ndarray) -> float:
    """Net flow through the crack; gas that leaves by the opening it entered does not count."""

    ports = solver.mesh.ports
    return 0.5 * float(np.abs(np.bincount(ports.tag, inflow[ports.dof])).sum())


def _follow_path(solver: _Solver, options: NetworkFlowSettings):
    """Solution reached by easing an artificial friction, then adding the turning term.

    The first solution is slow and laminar, hence close to the cubic law.  At the real
    friction the turning term is added in steps.  Where the gap jumps from face to
    face at high Reynolds number a steady solution with the whole term may not exist;
    the last complete solution is then returned with its share of the term.
    """

    value = solver.creeping()
    friction = solver.first_friction(value)
    value[solver.crossings] /= friction
    solver.gas.friction_factor = friction
    inflow, _, _ = solver.evaluate(value, derivatives=False)
    solver.update_closures(inflow)
    saved = solver.closures()
    iterations, ratio, accepted = 0, 4.0, None
    while friction != accepted:
        solver.gas.friction_factor = friction
        trial, inflow, _, residual, _, used = solver.newton(value, 15, 1.0e-7)
        iterations += max(used, 1)
        if float(np.abs(residual).max()) <= 1.0e-5:
            value, accepted = trial, friction
            solver.update_closures(inflow)
            saved = solver.closures()
            ratio = min(1.5 * ratio, 6.0) if used < 6 else ratio
        else:
            if accepted is None:
                accepted = 100.0 * friction
            else:
                solver.restore(saved)
            ratio = math.sqrt(ratio)
            if ratio < 1.01 or iterations >= options.max_iterations:
                break
        friction = max(1.0, accepted / ratio)

    good, value, final, used, note = _settle(solver, value, options)
    iterations += used
    if solver.gas.friction_factor != 1.0:
        good = False
        note = f"stopped at {solver.gas.friction_factor:.3g} times the real friction"
    if not good:
        return final, iterations, 0.0, 0.0, f"after {iterations} iterations: {note}"

    flow = _through_flow(solver, final[0])
    allowed = min(options.max_iterations, iterations + TURNING_ITERATIONS)
    start = (value, solver.closures())
    best = (0.0, *start)
    for upwind in (0.0, 1.0) if options.turning == "auto" else ():
        solver.upwind = upwind
        share, step = 0.0, 1.0
        value, saved = start
        solver.restore(saved)
        while share < 1.0 and step > 0.05 and iterations < allowed:
            solver.gas.turning = min(1.0, share + step)
            inflow, _, _ = solver.evaluate(value, derivatives=False)
            solver.update_closures(inflow)
            good, trial, _, used, _ = _settle(solver, value, options, 40)
            iterations += used
            if good:
                share, value, saved = solver.gas.turning, trial, solver.closures()
            else:
                solver.restore(saved)
                step *= 0.5
        if share > best[0]:
            best = (share, value, saved)
        if share == 1.0:
            break
    share, value, saved = best
    solver.restore(saved)
    solver.crossing = value[solver.crossings]
    # leave the solver in the state of the solution that is returned
    solver.gas.turning = share
    inflow, _, parts = solver.evaluate(value)
    _, port = solver.residual(value, inflow, solver.state[4])
    effect = _through_flow(solver, inflow) / flow - 1.0
    return (inflow, parts, port), iterations, share, effect, ""


def _opening_pressures(network: CrackNetwork, options: NetworkFlowSettings) -> dict[str, float]:
    given = {
        name if name.startswith("hole:") else f"hole:{name}": float(value)
        for name, value in options.hole_pressures.items()
    }
    holes = [name for name in network.edge_tags if name.startswith("hole:")]
    unknown = sorted(set(given) - set(holes))
    if unknown:
        raise ValueError(f"network flow: hole_pressures names {unknown}, absent from the network.")
    missing = sorted(set(holes) - set(given))
    if missing:
        raise ValueError(f"network flow: no pressure is given for {missing} in hole_pressures.")
    fixed = {"inlet": float(options.inlet_pressure), "outlet": float(options.outlet_pressure)}
    return {name: given.get(name, fixed.get(name, math.nan)) for name in network.edge_tags}


def _outlet_sensitivity(solver: _Solver, inflow, parts, port) -> float:
    """``-d ln(flow) / d ln(outlet pressure)`` from the converged linear system."""

    ports = solver.mesh.ports
    if "outlet" not in ports.names:
        return math.nan
    outlet = ports.tag == ports.names.index("outlet")
    total = float(np.maximum(inflow[ports.dof], 0.0).sum())
    if total <= 0.0:
        return math.nan
    load = np.zeros(solver.crossings.stop)
    load[ports.dof[outlet]] = port[2][outlet] / solver.range
    change = solver.solve_linear(solver.system(parts, port), load)
    response = parts[0] @ change[solver.nodes] + parts[1] @ change[solver.curls]
    response += solver.mesh.fold_drop.T @ change[solver.crossings]
    return float(response[ports.dof[outlet]].sum()) / total


def _finish(
    mesh: _Mesh,
    solver,
    final,
    options,
    warnings,
    converged,
    iterations,
    sensitivity,
    started,
    share=1.0,
) -> NetworkFlowResult:
    parents = int(mesh.parent.max()) + 1
    pressure = mesh.pocket_pressure.copy()
    flux = np.zeros((mesh.face_count, 3))
    mach = np.zeros(mesh.face_count)
    flows = {name: 0.0 for name in mesh.ports.names}
    max_mach = max_reynolds = fraction = balance = 0.0
    fixed = options.momentum_coefficient
    gamma = options.heat_capacity_ratio
    still = _Profile(
        np.array([1.0 if fixed is None else 0.0]), np.array([fixed or 1.0]), bool(fixed)
    )
    limit = float(still.speed(still.limit, gamma)[0])
    sonic_inside = False
    if solver is not None:
        inflow, port = final
        ports = mesh.ports
        t, size, pressure[mesh.face], flux[mesh.face], _, choked_points = solver.state
        inside, outside = solver.profile, solver.port_profile
        speed = inside.speed(t, gamma)
        limits = inside.speed(inside.limit, gamma)
        port_limits = outside.speed(outside.limit, gamma)
        mach[mesh.face] = speed.max(axis=1)
        all_mach = np.concatenate((speed.ravel(), outside.speed(port[3], gamma)))
        highest = int(np.argmax(all_mach))
        max_mach = float(all_mach[highest])
        limit = float(np.concatenate((limits.ravel(), port_limits))[highest])
        max_reynolds = float(2.0 * size.max() / options.dynamic_viscosity)
        flow = inflow[ports.dof]
        for index, name in enumerate(ports.names):
            flows[name] = float(flow[ports.tag == index].sum())
        entering = float(np.maximum(flow, 0.0).sum())
        balance = abs(float(flow.sum())) / entering if entering > 0.0 else 0.0
        sonic_inside = bool(np.any(choked_points))
        if "outlet" in ports.names:
            leaving = (ports.tag == ports.names.index("outlet")) & (flow < 0.0)
            total = float(flow[leaving].sum())
            if total < 0.0:
                fraction = abs(float(flow[leaving & port[4]].sum()) / total)
    choked = (fraction > 0.0 or sonic_inside) and abs(sensitivity) < 1.0e-3
    if max_reynolds > FRICTION_REYNOLDS_LIMIT:
        warnings.append(
            f"Reynolds number up to {max_reynolds:.2g}: above {FRICTION_REYNOLDS_LIMIT:.0e} the "
            "smooth-wall friction law is used outside the range intended here."
        )
    if abs(options.heat_capacity_ratio - 1.4) > 0.02 and options.momentum_coefficient is None:
        warnings.append(
            "The gas profile near the speed of sound was computed for air (ratio of heat "
            "capacities 1.4): the choked flow of another gas is off by a few per cent."
        )
    if fraction > 0.0 and not choked:
        warnings.append(
            f"The outlet is choked over part of its length ({100.0 * fraction:.0f} % of the "
            "leaving mass): the flow still rises a little when the outlet pressure falls."
        )
    area = mesh.all_area
    total_area = np.bincount(mesh.parent, area, minlength=parents)

    def to_parents(values: np.ndarray) -> np.ndarray:
        valid = np.isfinite(values)
        weight = np.bincount(mesh.parent, area * valid, minlength=parents)
        mean = np.bincount(mesh.parent, np.where(valid, values, 0.0) * area, minlength=parents)
        return np.where(weight > 0.0, mean / np.where(weight > 0.0, weight, 1.0), np.nan)

    face_flux = np.column_stack(
        [
            np.bincount(mesh.parent, flux[:, k] * area, minlength=parents) / total_area
            for k in range(3)
        ]
    )
    face_mach = np.zeros(parents)
    np.maximum.at(face_mach, mesh.parent, mach)
    return NetworkFlowResult(
        mass_flow_kg_s=flows.get("inlet", 0.0),
        mass_flow_out_kg_s=-flows.get("outlet", 0.0) + 0.0,
        hole_mass_flow_kg_s={
            name[len("hole:") :]: value for name, value in flows.items() if name.startswith("hole:")
        },
        mass_balance_error=balance,
        choked=bool(choked),
        choked_outlet_fraction=fraction,
        outlet_sensitivity=sensitivity,
        max_mach=max_mach,
        mach_limit=limit,
        max_reynolds=max_reynolds,
        turning_share=share,
        converged=converged,
        iterations=iterations,
        seconds=time.perf_counter() - started,
        face_pressure_pa=to_parents(pressure),
        face_mass_flux=face_flux,
        face_mach=face_mach,
        warnings=warnings,
    )
