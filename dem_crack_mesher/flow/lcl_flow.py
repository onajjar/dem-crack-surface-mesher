"""Local cubic law (LCL) flow solver on the structured crack-surface grid.

The crack is reduced to its mid-surface.  Each cell of the four-array surface
contract (``x``, ``y``, ``zmin``, ``zmax``) carries the cubic-law
transmissivity of its local gap, and the steady mass balance

    div( K grad u ) = 0,   u = P^2 (isothermal ideal gas)  or  u = P (liquid)

is solved with bilinear QUA4 finite elements on the projected ``x-y`` grid.
``K`` is the transmissivity tensor of the cell (m^3):

    projected plane :  K = eta * e^3/12 * I
    inclined plane  :  K = eta * e^3/12 * sqrt(det G) * G^-1,
                       G = I + grad(z_m) grad(z_m)^T

``G`` is the metric of the inclined mid-surface ``z_m = (zmin + zmax)/2``; the
second form is the exact image, on the projected plane, of the cubic law
written on the inclined mid-surface.  ``e`` is the wall-normal gap
``e_n = e_z / sqrt(det G)`` or the vertical opening ``e_z = zmax - zmin``.
``eta`` is a user modification factor: a constant, an expression of the local
opening, or a table.  Pressures are absolute, in pascals; lengths in metres.

The module has no GUI dependency.  ``lcl_postprocess`` draws the fields and
``lcl_gui`` embeds both in the Scientific Workbench.
"""

from __future__ import annotations

import argparse
import ast
import json
import math
import shutil
import sys
import time
from dataclasses import asdict, dataclass, field, fields, replace
from datetime import datetime
from pathlib import Path
from typing import Callable, Mapping, Sequence

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import label as label_regions
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu, spsolve

SUPPORTED_PLANES = ("inclined", "projected")
SUPPORTED_APERTURES = ("normal", "vertical")
SUPPORTED_FLUIDS = ("ideal_gas", "incompressible")
SUPPORTED_FLOW_DIRECTIONS = ("+y", "-y", "+x", "-x")
SUPPORTED_VISCOSITY_MODELS = ("constant", "sutherland")
SUPPORTED_BACKENDS = ("python", "castem")

RESULT_FILE = "lcl_results.h5"
SUMMARY_FILE = "lcl_summary.json"
FLOW_CURVE_FILE = "lcl_flow_curve.csv"
CASTEM_FOLDER = "castem"
RESULT_FORMAT = "dem-crack-surface-mesher/lcl"
RESULT_VERSION = 1

LogFunction = Callable[[str], None]

_TRUE = ("1", "true", "yes", "on")
_FALSE = ("0", "false", "no", "off")


def _finite(value: object) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def _positive(value: object) -> bool:
    return _finite(value) and value > 0.0


# --------------------------------------------------------------------------- settings
def parse_pressure_list(text: object) -> tuple[float, ...]:
    """Inlet pressures from ``"p"``, ``"p1, p2, ..."`` or ``"start:stop:step"``.

    The range form includes ``stop`` when it falls on the step grid.
    """

    if isinstance(text, (int, float)) and not isinstance(text, bool):
        values = (float(text),)
    else:
        raw = str(text).strip()
        if not raw:
            raise ValueError("LCL: inlet_pressure must not be empty.")
        try:
            if ":" in raw:
                parts = [float(item) for item in raw.split(":")]
                if len(parts) != 3:
                    raise ValueError
                start, stop, step = parts
                if not all(math.isfinite(part) for part in parts) or step <= 0.0 or stop < start:
                    raise ValueError
                if (stop - start) / step > 2000.0:
                    raise ValueError
                count = int(math.floor((stop - start) / step * (1.0 + 1.0e-12) + 1.0e-9)) + 1
                if count > 2000:
                    raise ValueError
                values = tuple(start + index * step for index in range(count))
            else:
                values = tuple(
                    float(item) for item in raw.replace(";", ",").split(",") if item.strip()
                )
        except (ValueError, OverflowError) as exc:
            raise ValueError(
                "LCL: inlet_pressure must be a number, a comma-separated list, or "
                "start:stop:step with step > 0, stop >= start and at most 2000 values."
            ) from exc
    if not values or not all(math.isfinite(value) and value > 0.0 for value in values):
        raise ValueError("LCL: every inlet pressure must be a finite absolute pressure > 0 Pa.")
    return values


@dataclass(frozen=True)
class LCLSettings:
    """Model, fluid, load and output options of one LCL calculation."""

    output_directory: str = "lcl_results"
    # --- solver: built-in SciPy solve, or the same problem solved by Cast3M
    backend: str = "python"
    castem_version: str = "25"
    castem_template: str = ""
    castem_timeout: float = 3600.0
    # --- permeability model
    plane: str = "inclined"
    aperture: str = "normal"
    eta: str = "1.0"
    eta_x: str = ""
    eta_y: str = ""
    eta_table: str = ""
    # --- fluid and loads (absolute pressures, Pa; temperatures, K)
    fluid: str = "ideal_gas"
    inlet_pressure: str = "111325.0"
    outlet_pressure: float = 101325.0
    temperature: float = 298.15
    inlet_temperature: float | None = None
    dynamic_viscosity: float = 1.831e-5
    viscosity_model: str = "constant"
    viscosity_reference_temperature: float = 298.15
    sutherland_constant: float = 110.4
    gas_constant: float = 287.05
    heat_capacity: float = 1004.4
    thermal_conductivity: float = 0.0261
    nusselt_number: float = 7.5407
    density: float | None = None
    # --- discretisation
    flow_direction: str = "+y"
    refinement: int = 1
    contact_threshold: float = 1.0e-6
    thermal_tolerance: float = 1.0e-9
    thermal_max_iterations: int = 60
    # --- outputs
    write_csv: bool = True
    write_figures: bool = True
    figure_dpi: int = 160
    archive_existing: bool = True

    def validated(self) -> LCLSettings:
        """The settings with plain Python numbers, after every check has passed."""

        values: dict[str, object] = {}
        for item in fields(self):
            value = getattr(self, item.name)
            if isinstance(value, (bool, np.bool_)):
                value = bool(value) if isinstance(item.default, bool) else value
            elif isinstance(value, (np.integer, np.floating, int, float)):
                if isinstance(item.default, int) and not isinstance(item.default, bool):
                    if isinstance(value, (int, np.integer)):
                        value = int(value)
                elif isinstance(item.default, float) or item.default is None:
                    value = float(value)
            values[item.name] = value
        settings = replace(self, **values)
        settings._check()
        return settings

    def _check(self) -> None:
        def integer(value: object) -> bool:
            return isinstance(value, int) and not isinstance(value, bool)

        checks = (
            (bool(str(self.output_directory).strip()), "output_directory must not be empty"),
            (self.backend in SUPPORTED_BACKENDS, f"backend must be one of {SUPPORTED_BACKENDS}"),
            (
                str(self.castem_version).strip().isdigit(),
                "castem_version must be numeric (example: 25 or 2025)",
            ),
            (_positive(self.castem_timeout), "castem_timeout must be > 0 s"),
            (self.plane in SUPPORTED_PLANES, f"plane must be one of {SUPPORTED_PLANES}"),
            (
                self.aperture in SUPPORTED_APERTURES,
                f"aperture must be one of {SUPPORTED_APERTURES}",
            ),
            (self.fluid in SUPPORTED_FLUIDS, f"fluid must be one of {SUPPORTED_FLUIDS}"),
            (
                self.flow_direction in SUPPORTED_FLOW_DIRECTIONS,
                f"flow_direction must be one of {SUPPORTED_FLOW_DIRECTIONS}",
            ),
            (
                self.viscosity_model in SUPPORTED_VISCOSITY_MODELS,
                f"viscosity_model must be one of {SUPPORTED_VISCOSITY_MODELS}",
            ),
            (_positive(self.outlet_pressure), "outlet_pressure must be > 0 Pa (absolute)"),
            (_positive(self.temperature), "temperature must be > 0 K"),
            (
                self.inlet_temperature is None or _positive(self.inlet_temperature),
                "inlet_temperature must be > 0 K when given",
            ),
            (_positive(self.dynamic_viscosity), "dynamic_viscosity must be > 0"),
            (
                _positive(self.viscosity_reference_temperature),
                "viscosity_reference_temperature must be > 0 K",
            ),
            (
                _finite(self.sutherland_constant) and self.sutherland_constant >= 0.0,
                "sutherland_constant must be >= 0 K",
            ),
            (_positive(self.gas_constant), "gas_constant must be > 0"),
            (
                _positive(self.heat_capacity)
                and (self.fluid != "ideal_gas" or self.heat_capacity > self.gas_constant),
                "heat_capacity must be > 0 and exceed gas_constant for an ideal gas",
            ),
            (_positive(self.thermal_conductivity), "thermal_conductivity must be > 0"),
            (_positive(self.nusselt_number), "nusselt_number must be > 0"),
            (self.density is None or _positive(self.density), "density must be > 0 when given"),
            (
                integer(self.refinement) and 1 <= self.refinement <= 64,
                "refinement must be an integer from 1 to 64",
            ),
            (
                _finite(self.contact_threshold) and self.contact_threshold >= 0.0,
                "contact_threshold must be >= 0",
            ),
            (_positive(self.thermal_tolerance), "thermal_tolerance must be > 0"),
            (
                integer(self.thermal_max_iterations) and self.thermal_max_iterations >= 1,
                "thermal_max_iterations must be >= 1",
            ),
            (
                integer(self.figure_dpi) and 50 <= self.figure_dpi <= 1200,
                "figure_dpi must be an integer from 50 to 1200",
            ),
        )
        for ok, message in checks:
            if not ok:
                raise ValueError(f"LCL: {message}.")
        pressures = self.inlet_pressures
        if min(pressures) <= self.outlet_pressure:
            raise ValueError(
                "LCL: every inlet pressure must exceed outlet_pressure "
                "(set flow_direction to reverse the flow)."
            )
        for label, text in (("eta", self.eta), ("eta_x", self.eta_x), ("eta_y", self.eta_y)):
            if text.strip():
                EtaExpression(text, label=label)
            elif label == "eta":
                raise ValueError("LCL: eta must not be empty (use 1.0 for the unmodified law).")
        # An incompressible liquid keeps its viscous heating, which the entry model omits.
        if self.thermal and self.fluid != "ideal_gas":
            raise ValueError(
                "LCL: the thermal entry model (inlet_temperature different from temperature) "
                "is available for fluid = ideal_gas only."
            )

    @property
    def inlet_pressures(self) -> tuple[float, ...]:
        return parse_pressure_list(self.inlet_pressure)

    @property
    def flow_axis(self) -> int:
        """Grid axis of the flow: 0 for ``x`` (columns), 1 for ``y`` (rows)."""

        return 0 if self.flow_direction.endswith("x") else 1

    @property
    def flow_sign(self) -> int:
        return -1 if self.flow_direction.startswith("-") else 1

    @property
    def thermal(self) -> bool:
        """True when the gas enters at a temperature other than the wall temperature."""

        return self.inlet_temperature is not None and not math.isclose(
            self.inlet_temperature, self.temperature, rel_tol=0.0, abs_tol=1.0e-12
        )

    @property
    def heat_capacity_ratio(self) -> float:
        return self.heat_capacity / (self.heat_capacity - self.gas_constant)

    def viscosity(self, temperature: np.ndarray | float) -> np.ndarray | float:
        """Dynamic viscosity at ``temperature`` (constant, or Sutherland's law)."""

        if self.viscosity_model == "constant":
            return self.dynamic_viscosity + 0.0 * temperature
        reference = self.viscosity_reference_temperature
        s = self.sutherland_constant
        return (
            self.dynamic_viscosity
            * (temperature / reference) ** 1.5
            * (reference + s)
            / (temperature + s)
        )


def settings_from_mapping(values: Mapping[str, object], **overrides: object) -> LCLSettings:
    """Settings from an INI ``[lcl]`` section or any string mapping (unknown keys rejected)."""

    known = {item.name: item for item in fields(LCLSettings)}
    optional_numbers = {"inlet_temperature", "density"}
    kwargs: dict[str, object] = {}
    for key, raw in values.items():
        key = str(key).strip().lower()
        if key == "enabled":
            continue
        if key not in known:
            raise ValueError(f"Unknown [lcl] option {key!r}.")
        text = str(raw).strip()
        default = known[key].default
        try:
            if key in optional_numbers:
                kwargs[key] = (
                    None if text.lower() in ("", "auto", "none", "wall") else float(text)
                )
            elif isinstance(default, bool):
                if text.lower() not in _TRUE + _FALSE:
                    raise ValueError(f"[lcl] {key} must be true or false.")
                kwargs[key] = text.lower() in _TRUE
            elif isinstance(default, int):
                kwargs[key] = int(text)
            elif isinstance(default, float):
                kwargs[key] = float(text)
            else:
                kwargs[key] = text
        except ValueError as exc:
            if str(exc).startswith("[lcl]"):
                raise
            kind = "an integer" if isinstance(default, int) else "a number"
            raise ValueError(f"[lcl] {key} = {text!r} is not {kind}.") from exc
    kwargs.update(overrides)
    return LCLSettings(**kwargs).validated()


def _json_safe(value):
    """Copy ``value`` with non-finite floats (incl. numpy scalars/arrays) as None."""
    if isinstance(value, Mapping):
        return {str(key): _json_safe(item) for key, item in value.items()}
    if isinstance(value, np.ndarray):
        return _json_safe(value.tolist())
    if isinstance(value, (list, tuple)):
        return [_json_safe(item) for item in value]
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def strict_json_dumps(value, **kwargs) -> str:
    """Serialize as strict JSON: NaN/Infinity become null."""
    return json.dumps(_json_safe(value), allow_nan=False, **kwargs)


def settings_to_mapping(settings: LCLSettings) -> dict[str, str]:
    """String values for an INI ``[lcl]`` section."""

    out = {}
    for key, value in asdict(settings).items():
        if value is None:
            out[key] = "auto"
        elif isinstance(value, bool):
            out[key] = "true" if value else "false"
        else:
            out[key] = repr(float(value)) if isinstance(value, float) else str(value)
    return out


# --------------------------------------------------------------------------- eta
ETA_VARIABLES = {
    "e": "opening used by the law (m): e_n or e_z according to `aperture`",
    "e_n": "local wall-normal gap (m)",
    "e_z": "local vertical opening zmax - zmin (m)",
    "e_um": "opening used by the law, in micrometres",
    "e_mm": "opening used by the law, in millimetres",
    "e_mean": "area-mean of the opening used by the law over the open cells (m)",
    "slope": "norm of the mid-surface slope, |grad z_m|",
    "x": "cell-centre x (m)",
    "y": "cell-centre y (m)",
    "pi": "3.14159...",
}


def _fold(function: Callable[[np.ndarray, np.ndarray], np.ndarray]) -> Callable[..., np.ndarray]:
    def folded(*args: np.ndarray) -> np.ndarray:
        if len(args) < 2:
            raise ValueError("min() and max() need at least two arguments.")
        out = args[0]
        for item in args[1:]:
            out = function(out, item)
        return out

    return folded


_ETA_FUNCTIONS: dict[str, tuple[Callable[..., np.ndarray], tuple[int, ...]]] = {
    "abs": (np.abs, (1,)),
    "sqrt": (np.sqrt, (1,)),
    "exp": (np.exp, (1,)),
    "log": (np.log, (1,)),
    "log10": (np.log10, (1,)),
    "tanh": (np.tanh, (1,)),
    "sin": (np.sin, (1,)),
    "cos": (np.cos, (1,)),
    "min": (_fold(np.minimum), ()),
    "max": (_fold(np.maximum), ()),
    "minimum": (np.minimum, (2,)),
    "maximum": (np.maximum, (2,)),
    "clip": (np.clip, (3,)),
    "where": (np.where, (3,)),
    "power": (np.power, (2,)),
}

_BINARY = {
    ast.Add: np.add,
    ast.Sub: np.subtract,
    ast.Mult: np.multiply,
    ast.Div: np.true_divide,
    ast.Pow: np.power,
    ast.Mod: np.mod,
}
_COMPARE = {
    ast.Lt: np.less,
    ast.LtE: np.less_equal,
    ast.Gt: np.greater,
    ast.GtE: np.greater_equal,
    ast.Eq: np.equal,
    ast.NotEq: np.not_equal,
}


class EtaExpression:
    """A modification factor written as an arithmetic expression of the opening.

    Only numbers, the variables of ``ETA_VARIABLES``, arithmetic, comparisons,
    ``a if cond else b`` and the functions of ``_ETA_FUNCTIONS`` (plus
    ``table(e)`` when a table is loaded) are accepted.  The expression is
    walked as a syntax tree; it is never passed to ``eval``.
    """

    def __init__(self, text: str, *, label: str = "eta") -> None:
        self.text = str(text).strip()
        self.label = label
        if not self.text:
            raise ValueError(f"LCL: {label} must not be empty.")
        try:
            self._tree = ast.parse(self.text, mode="eval")
        except (SyntaxError, ValueError, RecursionError, MemoryError) as exc:
            raise ValueError(f"LCL: {label} = {self.text!r} is not a valid expression.") from exc
        self.uses_table = False
        try:
            self._check(self._tree.body)
        except RecursionError as exc:
            raise self._fail("the expression is nested too deeply.") from exc

    def _fail(self, message: str) -> ValueError:
        return ValueError(f"LCL: {self.label} = {self.text!r}: {message}")

    def _check(self, node: ast.AST) -> None:
        if isinstance(node, ast.Constant):
            if isinstance(node.value, bool) or not isinstance(node.value, (int, float)):
                raise self._fail("only numbers are allowed as constants.")
            try:
                finite = math.isfinite(float(node.value))
            except OverflowError:
                finite = False
            if not finite:
                raise self._fail("a constant is too large.")
        elif isinstance(node, ast.Name):
            if node.id not in ETA_VARIABLES:
                raise self._fail(
                    f"unknown name {node.id!r}; variables are {', '.join(ETA_VARIABLES)}."
                )
        elif isinstance(node, ast.BinOp):
            if isinstance(node.op, ast.BitXor):
                raise self._fail("use ** for powers, not ^.")
            if type(node.op) not in _BINARY:
                raise self._fail("unsupported operator.")
            self._check(node.left)
            self._check(node.right)
        elif isinstance(node, ast.UnaryOp):
            if not isinstance(node.op, (ast.USub, ast.UAdd, ast.Not)):
                raise self._fail("unsupported unary operator.")
            self._check(node.operand)
        elif isinstance(node, ast.Compare):
            if any(type(op) not in _COMPARE for op in node.ops):
                raise self._fail("unsupported comparison.")
            for item in (node.left, *node.comparators):
                self._check(item)
        elif isinstance(node, ast.BoolOp):
            for item in node.values:
                self._check(item)
        elif isinstance(node, ast.IfExp):
            for item in (node.test, node.body, node.orelse):
                self._check(item)
        elif isinstance(node, ast.Call):
            if not isinstance(node.func, ast.Name) or node.keywords:
                raise self._fail("only plain function calls without keywords are allowed.")
            name = node.func.id
            if name == "table":
                self.uses_table = True
                if len(node.args) != 1:
                    raise self._fail("table() takes one argument, the opening in metres.")
            elif name not in _ETA_FUNCTIONS:
                raise self._fail(
                    f"unknown function {name!r}; functions are "
                    f"{', '.join(sorted(_ETA_FUNCTIONS))}, table."
                )
            else:
                arity = _ETA_FUNCTIONS[name][1]
                if arity and len(node.args) not in arity:
                    raise self._fail(f"{name}() takes {arity[0]} argument(s).")
                if not arity and len(node.args) < 2:
                    raise self._fail(f"{name}() needs at least two arguments.")
            for item in node.args:
                self._check(item)
        else:
            raise self._fail("unsupported syntax.")

    def _eval(self, node: ast.AST, variables: Mapping[str, object], table) -> object:
        if isinstance(node, ast.Constant):
            return float(node.value)
        if isinstance(node, ast.Name):
            return variables[node.id]
        if isinstance(node, ast.BinOp):
            return _BINARY[type(node.op)](
                self._eval(node.left, variables, table), self._eval(node.right, variables, table)
            )
        if isinstance(node, ast.UnaryOp):
            operand = self._eval(node.operand, variables, table)
            if isinstance(node.op, ast.Not):
                return np.logical_not(operand)
            return np.negative(operand) if isinstance(node.op, ast.USub) else operand
        if isinstance(node, ast.Compare):
            left = self._eval(node.left, variables, table)
            result: object = True
            for op, comparator in zip(node.ops, node.comparators):
                right = self._eval(comparator, variables, table)
                result = np.logical_and(result, _COMPARE[type(op)](left, right))
                left = right
            return result
        if isinstance(node, ast.BoolOp):
            combine = np.logical_and if isinstance(node.op, ast.And) else np.logical_or
            result = self._eval(node.values[0], variables, table)
            for item in node.values[1:]:
                result = combine(result, self._eval(item, variables, table))
            return result
        if isinstance(node, ast.IfExp):
            return np.where(
                self._eval(node.test, variables, table),
                self._eval(node.body, variables, table),
                self._eval(node.orelse, variables, table),
            )
        assert isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
        args = [self._eval(item, variables, table) for item in node.args]
        if node.func.id == "table":
            if table is None:
                raise self._fail("table() is used but no eta_table file is given.")
            return table(args[0])
        return _ETA_FUNCTIONS[node.func.id][0](*args)

    def __call__(
        self,
        variables: Mapping[str, object],
        *,
        table: Callable[[np.ndarray], np.ndarray] | None = None,
    ) -> np.ndarray:
        """Evaluate on arrays; the result has the broadcast shape of the variables."""

        missing = [name for name in ETA_VARIABLES if name not in variables and name != "pi"]
        if missing:
            raise KeyError(f"eta variables missing: {missing}")
        full = dict(variables)
        full["pi"] = math.pi
        with np.errstate(all="ignore"):
            value = self._eval(self._tree.body, full, table)
        shape = np.broadcast(*[np.asarray(full[name]) for name in ETA_VARIABLES]).shape
        return np.array(np.broadcast_to(np.asarray(value, dtype=float), shape), dtype=float)


class EtaTable:
    """Piecewise-linear ``eta(e)`` from a two-column table (opening in metres, eta).

    Outside the tabulated range the end values are held.
    """

    def __init__(self, opening: Sequence[float], eta: Sequence[float], *, source: str = "") -> None:
        opening_array = np.asarray(opening, dtype=float).ravel()
        eta_array = np.asarray(eta, dtype=float).ravel()
        if opening_array.size != eta_array.size or opening_array.size < 2:
            raise ValueError("LCL: an eta table needs at least two (opening, eta) rows.")
        if not (np.isfinite(opening_array).all() and np.isfinite(eta_array).all()):
            raise ValueError("LCL: the eta table contains non-finite values.")
        if np.any(opening_array < 0.0) or np.any(eta_array < 0.0):
            raise ValueError("LCL: eta-table openings and factors must be >= 0.")
        order = np.argsort(opening_array, kind="stable")
        self.opening = opening_array[order]
        self.eta = eta_array[order]
        if np.any(np.diff(self.opening) <= 0.0):
            raise ValueError("LCL: eta-table openings must be distinct.")
        self.source = source

    @classmethod
    def from_file(cls, path: Path) -> EtaTable:
        if not path.is_file():
            raise FileNotFoundError(f"LCL: eta table does not exist: {path}")
        rows: list[tuple[float, float]] = []
        for number, line in enumerate(path.read_text(encoding="utf-8-sig").splitlines(), 1):
            text = line.split("#", 1)[0].strip()
            if not text:
                continue
            parts = text.replace(";", ",").replace("\t", ",").split(",")
            if len(parts) == 1:
                parts = text.split()
            try:
                rows.append((float(parts[0]), float(parts[1])))
            except (ValueError, IndexError) as exc:
                if not rows:
                    continue  # a header line before the first data row
                raise ValueError(
                    f"LCL: eta table {path.name}, line {number}: expected 'opening, eta'."
                ) from exc
        if not rows:
            raise ValueError(f"LCL: eta table {path.name} holds no numeric rows.")
        data = np.asarray(rows, dtype=float)
        return cls(data[:, 0], data[:, 1], source=str(path))

    def __call__(self, opening: np.ndarray) -> np.ndarray:
        return np.interp(np.asarray(opening, dtype=float), self.opening, self.eta)


def evaluate_eta(
    settings: LCLSettings,
    opening: np.ndarray | float,
    *,
    table: EtaTable | None = None,
    e_n: np.ndarray | float | None = None,
    e_z: np.ndarray | float | None = None,
    e_mean: float | None = None,
    slope: np.ndarray | float = 0.0,
    x: np.ndarray | float = 0.0,
    y: np.ndarray | float = 0.0,
) -> tuple[np.ndarray, np.ndarray]:
    """``(eta_x, eta_y)`` for the given opening(s).

    Without ``e_n``/``e_z`` both are taken equal to ``opening`` (a flat crack),
    which is what a preview of ``eta(e)`` needs.
    """

    opening_array = np.asarray(opening, dtype=float)
    variables = {
        "e": opening_array,
        "e_n": opening_array if e_n is None else np.asarray(e_n, dtype=float),
        "e_z": opening_array if e_z is None else np.asarray(e_z, dtype=float),
        "e_um": opening_array * 1.0e6,
        "e_mm": opening_array * 1.0e3,
        "e_mean": float(np.mean(opening_array)) if e_mean is None else float(e_mean),
        "slope": np.asarray(slope, dtype=float),
        "x": np.asarray(x, dtype=float),
        "y": np.asarray(y, dtype=float),
    }
    base = EtaExpression(settings.eta, label="eta")
    out = []
    for label, text in (("eta_x", settings.eta_x), ("eta_y", settings.eta_y)):
        expression = EtaExpression(text, label=label) if text.strip() else base
        out.append(expression(variables, table=table))
    return out[0], out[1]


def load_eta_table(settings: LCLSettings, base_directory: Path | None = None) -> EtaTable | None:
    """The table named by ``eta_table`` (relative paths resolve against ``base_directory``)."""

    text = settings.eta_table.strip()
    if not text:
        return None
    path = Path(text).expanduser()
    if not path.is_absolute() and base_directory is not None:
        path = base_directory / path
    return EtaTable.from_file(path)


# --------------------------------------------------------------------------- geometry
def _rectilinear_axis(values: np.ndarray, axis: int, label: str) -> np.ndarray:
    array = np.asarray(values, dtype=float)
    if array.ndim == 1:
        return array
    if array.ndim != 2:
        raise ValueError(f"LCL: {label} must be a vector or a matrix.")
    line = array[0, :] if axis == 0 else array[:, 0]
    reference = line[None, :] if axis == 0 else line[:, None]
    scale = max(float(np.ptp(line)), 1.0e-300)
    if not np.allclose(array, reference, rtol=1.0e-10, atol=1.0e-9 * scale):
        raise ValueError(
            f"LCL: the {label} grid is not rectilinear; the solver needs x constant along "
            "each column and y constant along each row."
        )
    return np.array(line, dtype=float)


def _subdivide(axis: np.ndarray, level: int) -> np.ndarray:
    if level == 1:
        return axis
    fractions = np.arange(level) / level
    fine = (axis[:-1, None] + np.diff(axis)[:, None] * fractions[None, :]).ravel()
    return np.append(fine, axis[-1])


@dataclass(frozen=True)
class LCLGeometry:
    """Node axes, walls and cell fields of the (possibly refined) solver grid.

    Node arrays have shape ``(ny + 1, nx + 1)``; cell arrays ``(ny, nx)``.
    """

    x: np.ndarray
    y: np.ndarray
    zmin: np.ndarray
    zmax: np.ndarray
    e_z: np.ndarray
    e_n: np.ndarray
    slope_x: np.ndarray
    slope_y: np.ndarray
    open_cells: np.ndarray
    refinement: int = 1
    contact_threshold: float = 1.0e-6
    source_shape: tuple[int, int] = (0, 0)
    clipped_nodes: int = 0

    @property
    def shape(self) -> tuple[int, int]:
        return self.e_z.shape

    @property
    def dx(self) -> np.ndarray:
        return np.diff(self.x)

    @property
    def dy(self) -> np.ndarray:
        return np.diff(self.y)

    @property
    def x_cells(self) -> np.ndarray:
        return 0.5 * (self.x[1:] + self.x[:-1])

    @property
    def y_cells(self) -> np.ndarray:
        return 0.5 * (self.y[1:] + self.y[:-1])

    @property
    def z_mid(self) -> np.ndarray:
        return 0.5 * (self.zmin + self.zmax)

    @property
    def metric_root(self) -> np.ndarray:
        """``sqrt(det G) = sqrt(1 + |grad z_m|^2)`` at the cell centres."""

        return np.sqrt(1.0 + self.slope_x**2 + self.slope_y**2)

    @property
    def cell_area(self) -> np.ndarray:
        """Projected cell areas."""

        return np.outer(self.dy, self.dx)

    @property
    def closed_nodes(self) -> np.ndarray:
        return (self.zmax - self.zmin) < self.contact_threshold


def build_geometry(
    x: np.ndarray,
    y: np.ndarray,
    zmin: np.ndarray,
    zmax: np.ndarray,
    *,
    refinement: int = 1,
    contact_threshold: float = 1.0e-6,
) -> LCLGeometry:
    """Cell fields of the structured wall pair.

    ``x`` and ``y`` are the matrices of the CSV contract (or their axes).  The
    walls are refined bilinearly ``refinement`` times.  At a cell centre the
    mid-surface slope is the mean of the two opposite edge differences, the
    vertical opening ``e_z`` the mean of the four corner gaps and the
    wall-normal gap ``e_n = e_z / sqrt(1 + |grad z_m|^2)``.  A cell is closed
    (impermeable) when any of its corners has a gap below ``contact_threshold``.
    """

    x_axis = _rectilinear_axis(x, 0, "x")
    y_axis = _rectilinear_axis(y, 1, "y")
    lower = np.array(zmin, dtype=float)
    upper = np.array(zmax, dtype=float)
    if lower.shape != (y_axis.size, x_axis.size) or upper.shape != lower.shape:
        raise ValueError(
            f"LCL: zmin {lower.shape} and zmax {upper.shape} must both have the grid shape "
            f"({y_axis.size}, {x_axis.size})."
        )
    if min(lower.shape) < 2:
        raise ValueError("LCL: the surface grid needs at least 2 x 2 points.")
    for label, values in (("x", x_axis), ("y", y_axis), ("zmin", lower), ("zmax", upper)):
        if not np.isfinite(values).all():
            raise ValueError(f"LCL: {label} contains non-finite values.")
    for label, axis in (("x", x_axis), ("y", y_axis)):
        steps = np.diff(axis)
        if not (np.all(steps > 0.0) or np.all(steps < 0.0)):
            raise ValueError(f"LCL: the {label} axis must be strictly monotonic.")
    if x_axis[0] > x_axis[-1]:
        x_axis, lower, upper = x_axis[::-1].copy(), lower[:, ::-1].copy(), upper[:, ::-1].copy()
    if y_axis[0] > y_axis[-1]:
        y_axis, lower, upper = y_axis[::-1].copy(), lower[::-1].copy(), upper[::-1].copy()
    source_shape = lower.shape
    if isinstance(refinement, bool) or not isinstance(refinement, (int, np.integer)):
        raise ValueError("LCL: refinement must be an integer >= 1.")
    if refinement < 1:
        raise ValueError("LCL: refinement must be an integer >= 1.")
    if refinement > 1:
        fine_x = _subdivide(x_axis, int(refinement))
        fine_y = _subdivide(y_axis, int(refinement))
        mesh_y, mesh_x = np.meshgrid(fine_y, fine_x, indexing="ij")
        lower = RegularGridInterpolator((y_axis, x_axis), lower)((mesh_y, mesh_x))
        upper = RegularGridInterpolator((y_axis, x_axis), upper)((mesh_y, mesh_x))
        x_axis, y_axis = fine_x, fine_y

    gap = upper - lower
    clipped = int(np.count_nonzero(gap < 0.0))
    gap = np.clip(gap, 0.0, None)
    mid = lower + 0.5 * gap
    dx = np.diff(x_axis)[None, :]
    dy = np.diff(y_axis)[:, None]
    slope_x = 0.5 * ((mid[:-1, 1:] - mid[:-1, :-1]) + (mid[1:, 1:] - mid[1:, :-1])) / dx
    slope_y = 0.5 * ((mid[1:, :-1] - mid[:-1, :-1]) + (mid[1:, 1:] - mid[:-1, 1:])) / dy
    e_z = 0.25 * (gap[:-1, :-1] + gap[1:, :-1] + gap[:-1, 1:] + gap[1:, 1:])
    e_n = e_z / np.sqrt(1.0 + slope_x**2 + slope_y**2)
    node_closed = gap < contact_threshold
    closed = node_closed[:-1, :-1] | node_closed[1:, :-1] | node_closed[:-1, 1:] | node_closed[1:, 1:]
    return LCLGeometry(
        x=x_axis,
        y=y_axis,
        zmin=lower,
        zmax=lower + gap,
        e_z=e_z,
        e_n=e_n,
        slope_x=slope_x,
        slope_y=slope_y,
        open_cells=~closed & (e_z > 0.0),
        refinement=int(refinement),
        contact_threshold=float(contact_threshold),
        source_shape=(int(source_shape[0]), int(source_shape[1])),
        clipped_nodes=clipped,
    )


@dataclass(frozen=True)
class Permeability:
    """Cell transmissivity tensor ``K`` (m^3) and the factors that built it."""

    k11: np.ndarray
    k12: np.ndarray
    k22: np.ndarray
    eta_x: np.ndarray
    eta_y: np.ndarray
    opening: np.ndarray

    def permeability(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Permeability tensor ``k = K / e`` (m^2); zero where the cell is closed."""

        with np.errstate(divide="ignore", invalid="ignore"):
            inverse = np.where(self.opening > 0.0, 1.0 / self.opening, 0.0)
        return self.k11 * inverse, self.k12 * inverse, self.k22 * inverse


def build_permeability(
    geometry: LCLGeometry,
    settings: LCLSettings,
    *,
    table: EtaTable | None = None,
) -> Permeability:
    """Transmissivity tensor of every cell for the chosen plane, opening and eta.

    With ``T = e^3/12`` the unmodified tensor is ``T I`` on the projected plane
    and ``T sqrt(g) G^-1`` on the inclined plane.  The modification factors
    scale it as ``K_ij -> sqrt(eta_i eta_j) K_ij``, which keeps ``K`` symmetric
    positive definite and reduces to ``eta K`` when ``eta_x = eta_y``.
    """

    opening = geometry.e_n if settings.aperture == "normal" else geometry.e_z
    open_cells = geometry.open_cells
    area = geometry.cell_area
    open_area = float(area[open_cells].sum())
    e_mean = float((opening * area)[open_cells].sum() / open_area) if open_area > 0.0 else 0.0
    mesh_x, mesh_y = np.meshgrid(geometry.x_cells, geometry.y_cells)
    eta_x, eta_y = evaluate_eta(
        settings,
        opening,
        table=table,
        e_n=geometry.e_n,
        e_z=geometry.e_z,
        e_mean=e_mean,
        slope=np.hypot(geometry.slope_x, geometry.slope_y),
        x=mesh_x,
        y=mesh_y,
    )
    for label, values in (("eta_x", eta_x), ("eta_y", eta_y)):
        active = values[open_cells]
        if not np.isfinite(active).all():
            raise ValueError(f"LCL: {label} is not finite on {int((~np.isfinite(active)).sum())} open cell(s).")
        if np.any(active < 0.0):
            raise ValueError(f"LCL: {label} is negative on {int((active < 0.0).sum())} open cell(s).")
    one_sided = open_cells & ((eta_x == 0.0) != (eta_y == 0.0))
    if one_sided.any():
        raise ValueError(
            f"LCL: eta_x and eta_y must vanish together; only one of them is zero on "
            f"{int(one_sided.sum())} open cell(s). Use a small positive factor instead."
        )
    eta_x = np.where(open_cells, eta_x, 0.0)
    eta_y = np.where(open_cells, eta_y, 0.0)
    transmissivity = np.where(open_cells, opening**3 / 12.0, 0.0)
    if settings.plane == "inclined":
        root = geometry.metric_root
        k11 = transmissivity * (1.0 + geometry.slope_y**2) / root
        k12 = -transmissivity * geometry.slope_x * geometry.slope_y / root
        k22 = transmissivity * (1.0 + geometry.slope_x**2) / root
    else:
        k11 = transmissivity.copy()
        k12 = np.zeros_like(transmissivity)
        k22 = transmissivity.copy()
    return Permeability(
        k11=k11 * eta_x,
        k12=k12 * np.sqrt(eta_x) * np.sqrt(eta_y),
        k22=k22 * eta_y,
        eta_x=eta_x,
        eta_y=eta_y,
        opening=np.where(open_cells, opening, 0.0),
    )


# --------------------------------------------------------------------------- finite elements
# Reference QUA4 corners in the order (j, i), (j, i+1), (j+1, i+1), (j+1, i).
_XI = np.array([-1.0, 1.0, 1.0, -1.0])
_ET = np.array([-1.0, -1.0, 1.0, 1.0])
_KXX = np.outer(_XI, _XI) * (1.0 + np.outer(_ET, _ET) / 3.0) / 4.0
_KYY = np.outer(_ET, _ET) * (1.0 + np.outer(_XI, _XI) / 3.0) / 4.0
_KXY = (np.outer(_XI, _ET) + np.outer(_ET, _XI)) / 4.0


def _cell_nodes(shape: tuple[int, int]) -> np.ndarray:
    """Node numbers of every cell, shape ``(ny, nx, 4)``, in reference order."""

    ny, nx = shape
    index = np.arange((ny + 1) * (nx + 1)).reshape(ny + 1, nx + 1)
    return np.stack((index[:-1, :-1], index[:-1, 1:], index[1:, 1:], index[1:, :-1]), axis=-1)


def assemble_conductance(
    c11: np.ndarray,
    c12: np.ndarray,
    c22: np.ndarray,
    open_cells: np.ndarray,
    dx: np.ndarray,
    dy: np.ndarray,
) -> csr_matrix:
    """Exactly integrated QUA4 matrix of ``-div(C grad u)`` with one tensor per cell."""

    ny, nx = open_cells.shape
    ratio = (dy[:, None] / dx[None, :])[open_cells]
    element = (
        (c11[open_cells] * ratio)[:, None, None] * _KXX
        + (c22[open_cells] / ratio)[:, None, None] * _KYY
        + c12[open_cells][:, None, None] * _KXY
    )
    nodes = _cell_nodes((ny, nx))[open_cells]
    rows = np.repeat(nodes, 4, axis=1).ravel()
    cols = np.tile(nodes, (1, 4)).ravel()
    size = (ny + 1) * (nx + 1)
    return coo_matrix((element.ravel(), (rows, cols)), shape=(size, size)).tocsr()


@dataclass(frozen=True)
class _Topology:
    """Boundary and connectivity sets of the open region (flat node indices)."""

    active: np.ndarray
    inlet: np.ndarray
    outlet: np.ndarray
    isolated: np.ndarray
    percolating: bool
    isolated_cells: np.ndarray
    # pairs of open cells that touch only at a corner, and whether a path of
    # cells sharing edges joins the inlet to the outlet
    corner_junctions: int = 0
    edge_percolating: bool = True


def _topology(open_cells: np.ndarray, settings: LCLSettings) -> _Topology:
    ny, nx = open_cells.shape
    node_shape = (ny + 1, nx + 1)
    active = np.zeros(node_shape, dtype=bool)
    active[:-1, :-1] |= open_cells
    active[:-1, 1:] |= open_cells
    active[1:, 1:] |= open_cells
    active[1:, :-1] |= open_cells
    edge = np.zeros(node_shape, dtype=bool)
    other = np.zeros(node_shape, dtype=bool)
    first, last = (0, -1) if settings.flow_sign > 0 else (-1, 0)
    if settings.flow_axis == 0:
        edge[:, first] = True
        other[:, last] = True
    else:
        edge[first, :] = True
        other[last, :] = True
    inlet = (edge & active).ravel()
    outlet = (other & active).ravel()
    active_flat = active.ravel()

    nodes = _cell_nodes((ny, nx))[open_cells]
    size = active_flat.size
    if nodes.size:
        links = coo_matrix(
            (
                np.ones(3 * nodes.shape[0]),
                (np.repeat(nodes[:, 0], 3), nodes[:, 1:].ravel()),
            ),
            shape=(size, size),
        )
        _, labels = connected_components(links, directed=False)
    else:
        labels = np.arange(size)
    count = int(labels.max()) + 1 if labels.size else 0
    has_inlet = np.zeros(count, dtype=bool)
    has_outlet = np.zeros(count, dtype=bool)
    has_inlet[labels[inlet]] = True
    has_outlet[labels[outlet]] = True
    isolated = active_flat & ~(has_inlet | has_outlet)[labels]
    isolated_cells = np.zeros((ny, nx), dtype=bool)
    if nodes.size:
        isolated_cells[open_cells] = isolated[nodes[:, 0]]
    junctions = (
        open_cells[:-1, :-1] & open_cells[1:, 1:] & ~open_cells[:-1, 1:] & ~open_cells[1:, :-1]
    ) | (open_cells[:-1, 1:] & open_cells[1:, :-1] & ~open_cells[:-1, :-1] & ~open_cells[1:, 1:])
    regions, _ = label_regions(open_cells)  # cells joined through shared edges
    if settings.flow_axis == 0:
        entry, leave = regions[:, first], regions[:, last]
    else:
        entry, leave = regions[first, :], regions[last, :]
    return _Topology(
        active=active_flat,
        inlet=inlet,
        outlet=outlet,
        isolated=isolated,
        percolating=bool(np.any(has_inlet & has_outlet)),
        isolated_cells=isolated_cells,
        corner_junctions=int(junctions.sum()),
        edge_percolating=bool(np.intersect1d(entry[entry > 0], leave[leave > 0]).size),
    )


def _solve_dirichlet(
    matrix: csr_matrix,
    topology: _Topology,
    inlet_value: float,
    outlet_value: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Nodal potential (NaN off the connected open region) and nodal injections ``A u``."""

    size = matrix.shape[0]
    fixed = topology.inlet | topology.outlet
    free = topology.active & ~fixed & ~topology.isolated
    values = np.zeros(size)
    values[topology.inlet] = inlet_value
    values[topology.outlet] = outlet_value
    free_index = np.flatnonzero(free)
    if free_index.size:
        fixed_index = np.flatnonzero(fixed)
        rows = matrix[free_index]
        block = rows[:, free_index].tocsc()
        rhs = -(rows[:, fixed_index] @ values[fixed_index])
        scale = float(np.abs(block.diagonal()).max())
        if not scale > 0.0:
            raise ValueError("LCL: the open region has zero conductance.")
        values[free_index] = splu(block / scale).solve(rhs / scale)
    injection = matrix @ values
    potential = np.where(topology.active & ~topology.isolated, values, np.nan)
    return potential, injection


class _PotentialSolver:
    """Solves ``div(C grad u) = 0`` for a cell tensor ``C`` with the chosen backend.

    Both backends return the potential on the nodes and the nodal injections
    ``A u`` evaluated with the matrix assembled here, so everything derived
    from them (flows, fluxes, temperature) is computed the same way.  The
    Cast3M reaction sums are kept alongside for the report.
    """

    def __init__(
        self,
        geometry: LCLGeometry,
        topology: _Topology,
        settings: LCLSettings,
        solved_cells: np.ndarray,
        *,
        castem_directory: Path | None,
        base_directory: Path | None,
        log: LogFunction,
    ) -> None:
        self.geometry = geometry
        self.topology = topology
        self.settings = settings
        self.solved_cells = solved_cells
        self.log = log
        self.castem_runs: list[dict[str, object]] = []
        self.castem_directory = castem_directory
        self._temporary = None
        self.use_castem = settings.backend == "castem" and topology.percolating
        self.template: str | None = None
        if self.use_castem:
            text = settings.castem_template.strip()
            if text:
                path = Path(text).expanduser()
                if not path.is_absolute() and base_directory is not None:
                    path = base_directory / path
                if not path.is_file():
                    raise FileNotFoundError(f"LCL: Cast3M template does not exist: {path}")
                self.template = path.read_text(encoding="utf-8")
            if self.castem_directory is None:
                import tempfile

                self._temporary = tempfile.TemporaryDirectory(prefix="lcl_castem_")
                self.castem_directory = Path(self._temporary.name)

    def close(self) -> None:
        if self._temporary is not None:
            self._temporary.cleanup()
            self._temporary = None

    def solve(
        self,
        c11: np.ndarray,
        c12: np.ndarray,
        c22: np.ndarray,
        inlet_value: float,
        outlet_value: float,
    ) -> tuple[csr_matrix, np.ndarray, np.ndarray]:
        """``(matrix, nodal potential, nodal injections)``; potential is NaN off the solved region."""

        geometry, topology = self.geometry, self.topology
        matrix = assemble_conductance(c11, c12, c22, self.solved_cells, geometry.dx, geometry.dy)
        if not self.use_castem:
            potential, injection = _solve_dirichlet(matrix, topology, inlet_value, outlet_value)
            return matrix, potential, injection

        from dem_crack_mesher.flow.lcl_castem import solve_unit_problem

        assert self.castem_directory is not None
        solution = solve_unit_problem(
            c11,
            c12,
            c22,
            self.solved_cells,
            geometry.dx,
            geometry.dy,
            self.settings.flow_axis,
            self.settings.flow_sign,
            self.castem_directory / f"solve_{len(self.castem_runs) + 1:04d}",
            version=self.settings.castem_version,
            template=self.template,
            timeout=self.settings.castem_timeout,
            log=self.log,
        )
        phi = solution.phi.ravel()
        solved_nodes = topology.active & ~topology.isolated
        if not np.array_equal(np.isfinite(phi), solved_nodes):
            raise RuntimeError(
                "LCL: the Cast3M mesh does not cover the same nodes as the open region "
                f"({int(np.isfinite(phi).sum())} against {int(solved_nodes.sum())})."
            )
        unit = np.where(solved_nodes, phi, 0.0)
        if (
            np.abs(unit[topology.inlet] - 1.0).max(initial=0.0) > 1.0e-9
            or np.abs(unit[topology.outlet]).max(initial=0.0) > 1.0e-9
        ):
            raise RuntimeError(
                "LCL: the Cast3M deck did not impose phi = 1 on the inlet and 0 on the outlet "
                f"(see {solution.directory})."
            )
        free = solved_nodes & ~(topology.inlet | topology.outlet)
        residual = float(np.abs((matrix @ unit)[free]).max(initial=0.0))
        if residual > 1.0e-7 * float(np.abs(matrix.diagonal()).max()):
            raise RuntimeError(
                "LCL: the Cast3M potential does not satisfy the equations assembled by the "
                f"tool (relative residual {residual / float(np.abs(matrix.diagonal()).max()):.2e}); "
                f"the deck solves another problem (see {solution.directory})."
            )
        values = np.where(solved_nodes, outlet_value + phi * (inlet_value - outlet_value), 0.0)
        injection = matrix @ values
        assembled = float(injection[topology.inlet].sum()) / (inlet_value - outlet_value)
        report = solution.report()
        report["conductance_from_potential"] = assembled
        report["reaction_against_potential"] = (
            abs(solution.conductance_in / assembled - 1.0) if assembled != 0.0 else 0.0
        )
        self.castem_runs.append(report)
        return matrix, np.where(solved_nodes, values, np.nan), injection


def _cell_mean(nodes: np.ndarray) -> np.ndarray:
    return 0.25 * (nodes[:-1, :-1] + nodes[:-1, 1:] + nodes[1:, 1:] + nodes[1:, :-1])


def _cell_gradient(nodes: np.ndarray, dx: np.ndarray, dy: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Gradient of the bilinear interpolant at the cell centres."""

    grad_x = 0.5 * ((nodes[:-1, 1:] - nodes[:-1, :-1]) + (nodes[1:, 1:] - nodes[1:, :-1])) / dx[None, :]
    grad_y = 0.5 * ((nodes[1:, :-1] - nodes[:-1, :-1]) + (nodes[1:, 1:] - nodes[:-1, 1:])) / dy[:, None]
    return grad_x, grad_y


# --------------------------------------------------------------------------- results
@dataclass
class LCLCase:
    """Fields and integrated quantities of one load."""

    inlet_pressure: float
    outlet_pressure: float
    node_fields: dict[str, np.ndarray]
    cell_fields: dict[str, np.ndarray]
    summary: dict[str, object]


@dataclass
class LCLResult:
    """Everything one LCL calculation produced."""

    settings: LCLSettings
    geometry: LCLGeometry
    permeability: Permeability
    cases: list[LCLCase]
    summary: dict[str, object]
    exported_files: dict[str, str] = field(default_factory=dict)
    #: the table behind ``table(e)``, kept with the result so that it can be drawn later
    eta_table: EtaTable | None = None

    @property
    def flow_axis_name(self) -> str:
        return "x" if self.settings.flow_axis == 0 else "y"


def _reference_lengths(geometry: LCLGeometry, settings: LCLSettings) -> tuple[float, float]:
    """Projected ``(length along the flow, width across it)``."""

    span_x = float(geometry.x[-1] - geometry.x[0])
    span_y = float(geometry.y[-1] - geometry.y[0])
    return (span_x, span_y) if settings.flow_axis == 0 else (span_y, span_x)


def _mass_coefficient(
    settings: LCLSettings,
    temperature: np.ndarray | float,
    density: float | None,
) -> np.ndarray | float:
    """Factor turning ``K grad u`` into a mass flux per unit width (kg m^-1 s^-1)."""

    viscosity = settings.viscosity(temperature)
    if settings.fluid == "ideal_gas":
        return 1.0 / (2.0 * viscosity * settings.gas_constant * temperature)
    assert density is not None
    return density / viscosity


def _potential(settings: LCLSettings, pressure: float) -> float:
    return pressure**2 if settings.fluid == "ideal_gas" else pressure


def _thermal_field(
    matrix: csr_matrix,
    potential: np.ndarray,
    injection: np.ndarray,
    exchange: np.ndarray,
    topology: _Topology,
    settings: LCLSettings,
) -> np.ndarray:
    """Nodal gas temperature above the wall temperature, ``T - T_w``.

    A conservative upwind enthalpy balance, solved for the excess temperature so
    that it stays accurate where the gas has almost reached the wall temperature.

    ``F_ij = -A_ij (u_i - u_j)`` is the mass flow from node ``i`` to node ``j``
    (antisymmetric, and summing to the nodal injection because the rows of the
    stiffness matrix sum to zero).  Each node mixes the enthalpy carried in by
    its upstream neighbours and by the inlet with the heat exchanged with the
    walls, ``H_i (T_w - T_i)``; ``T_i`` is therefore a convex combination of the
    upstream temperatures, the inlet temperature and the wall temperature.
    """

    wall = settings.temperature
    inlet_temperature = settings.inlet_temperature
    assert inlet_temperature is not None
    cp = settings.heat_capacity
    solved = topology.active & ~topology.isolated
    values = np.where(solved, potential, 0.0)
    links = matrix.tocoo()
    off = links.row != links.col
    row, col = links.row[off], links.col[off]
    flow = -links.data[off] * (values[row] - values[col])
    incoming = flow < 0.0
    row, col, weight = row[incoming], col[incoming], -flow[incoming] * cp
    # Gas entering through a boundary node carries its reservoir temperature: the
    # inlet temperature on the inlet edge, the wall temperature on the outlet edge
    # (a discrete solution can show a little backflow there).
    boundary = topology.inlet | topology.outlet
    boundary_in = np.where(boundary, np.clip(injection, 0.0, None), 0.0) * cp
    reservoir = np.where(topology.inlet, inlet_temperature, wall)
    size = matrix.shape[0]
    diagonal = np.bincount(row, weights=weight, minlength=size) + boundary_in + exchange
    rhs = boundary_in * (reservoir - wall)
    idle = ~solved | (diagonal <= 0.0)
    diagonal = np.where(idle, 1.0, diagonal)
    rhs = np.where(idle, 0.0, rhs)
    keep = ~idle[row]
    system = coo_matrix(
        (
            np.concatenate((diagonal, -weight[keep])),
            (np.concatenate((np.arange(size), row[keep])), np.concatenate((np.arange(size), col[keep]))),
        ),
        shape=(size, size),
    ).tocsc()
    return spsolve(system, rhs)


def _solve_case(
    geometry: LCLGeometry,
    permeability: Permeability,
    topology: _Topology,
    settings: LCLSettings,
    inlet_pressure: float,
    unit: tuple[np.ndarray, np.ndarray] | None,
    solver: _PotentialSolver,
) -> LCLCase:
    """One load: potential, temperature, cell fluxes and integrated quantities."""

    ny, nx = geometry.shape
    node_shape = (ny + 1, nx + 1)
    dx, dy = geometry.dx, geometry.dy
    outlet_pressure = settings.outlet_pressure
    wall = settings.temperature
    open_cells = geometry.open_cells
    solved_cells = open_cells & ~topology.isolated_cells
    density = None
    if settings.fluid == "incompressible":
        density = (
            float(settings.density)
            if settings.density is not None
            else 0.5 * (inlet_pressure + outlet_pressure) / (settings.gas_constant * wall)
        )
    u_in = _potential(settings, inlet_pressure)
    u_out = _potential(settings, outlet_pressure)
    iterations = 0
    residual = 0.0
    temperature_nodes = np.full(node_shape, wall)
    excess = np.zeros(node_shape[0] * node_shape[1])  # T - T_wall on the nodes

    if not settings.thermal:
        assert unit is not None
        phi, unit_injection = unit
        coefficient = float(_mass_coefficient(settings, wall, density))
        potential = u_out + phi * (u_in - u_out)
        injection = unit_injection * coefficient * (u_in - u_out)
        cell_coefficient = np.full((ny, nx), coefficient)
    else:
        root = geometry.metric_root if settings.plane == "inclined" else np.ones((ny, nx))
        with np.errstate(divide="ignore", invalid="ignore"):
            cell_exchange = np.where(
                solved_cells,
                settings.nusselt_number
                * settings.thermal_conductivity
                / np.where(geometry.e_n > 0.0, geometry.e_n, 1.0)
                * root
                * geometry.cell_area,
                0.0,
            )
        exchange = np.zeros(node_shape)
        for rows, cols in (
            (slice(None, -1), slice(None, -1)),
            (slice(None, -1), slice(1, None)),
            (slice(1, None), slice(1, None)),
            (slice(1, None), slice(None, -1)),
        ):
            exchange[rows, cols] += 0.25 * cell_exchange
        exchange = exchange.ravel()
        cell_temperature = np.full((ny, nx), wall)
        potential = np.full(node_shape, np.nan).ravel()
        injection = np.zeros(potential.size)
        cell_coefficient = np.zeros((ny, nx))
        converged = False
        previous_flow = math.nan
        for iterations in range(1, settings.thermal_max_iterations + 1):
            cell_coefficient = np.asarray(
                _mass_coefficient(settings, cell_temperature, density), dtype=float
            ) * np.ones((ny, nx))
            matrix, potential, injection = solver.solve(
                permeability.k11 * cell_coefficient,
                permeability.k12 * cell_coefficient,
                permeability.k22 * cell_coefficient,
                u_in,
                u_out,
            )
            excess = _thermal_field(matrix, potential, injection, exchange, topology, settings)
            new_nodes = wall + excess.reshape(node_shape)
            flow = float(injection[topology.inlet].sum())
            residual = float(np.max(np.abs(new_nodes - temperature_nodes))) / wall
            flow_change = (
                abs(flow - previous_flow) / abs(flow) if flow != 0.0 and iterations > 1 else math.inf
            )
            temperature_nodes = new_nodes
            cell_temperature = _cell_mean(temperature_nodes)
            previous_flow = flow
            if residual < settings.thermal_tolerance and flow_change < settings.thermal_tolerance:
                converged = True
                break
        if not converged and topology.percolating:
            raise RuntimeError(
                f"LCL: the temperature coupling did not converge in "
                f"{settings.thermal_max_iterations} iterations (residual {residual:.3g})."
            )

    potential_nodes = np.asarray(potential, dtype=float).reshape(node_shape)
    overshoot = 0.0
    if np.isfinite(potential_nodes).any() and u_in > u_out:
        lowest = float(np.nanmin(potential_nodes))
        highest = float(np.nanmax(potential_nodes))
        overshoot = max(0.0, highest - u_in, u_out - lowest) / (u_in - u_out)
        if settings.fluid == "ideal_gas" and lowest <= 0.0:
            raise ValueError(
                "LCL: the finite-element solution undershoots the outlet value and P^2 is "
                f"negative at {int(np.count_nonzero(potential_nodes <= 0.0))} node(s) "
                "(strongly anisotropic tensor on a coarse grid, outlet pressure close to "
                "vacuum). Raise the refinement or the outlet pressure, or use plane = projected."
            )
    if settings.fluid == "ideal_gas":
        pressure_nodes = np.sqrt(np.clip(potential_nodes, 0.0, None))
    else:
        pressure_nodes = potential_nodes.copy()
    pressure_nodes = np.where(np.isfinite(potential_nodes), pressure_nodes, np.nan)
    active_nodes = np.isfinite(potential_nodes)
    temperature_out = np.where(active_nodes, temperature_nodes, np.nan)

    filled = np.where(active_nodes, potential_nodes, 0.0)
    grad_x, grad_y = _cell_gradient(filled, dx, dy)
    flux_x = -cell_coefficient * (permeability.k11 * grad_x + permeability.k12 * grad_y)
    flux_y = -cell_coefficient * (permeability.k12 * grad_x + permeability.k22 * grad_y)
    cell_potential = _cell_mean(filled)
    cell_temperature = _cell_mean(temperature_nodes)
    if settings.fluid == "ideal_gas":
        cell_pressure = np.sqrt(np.clip(cell_potential, 0.0, None))
        cell_density = cell_pressure / (settings.gas_constant * cell_temperature)
    else:
        cell_pressure = cell_potential
        cell_density = np.full((ny, nx), density)
    root = geometry.metric_root if settings.plane == "inclined" else np.ones((ny, nx))
    with np.errstate(divide="ignore", invalid="ignore"):
        section = cell_density * permeability.opening * root
        velocity_x = np.where(solved_cells, flux_x / section, np.nan)
        velocity_y = np.where(solved_cells, flux_y / section, np.nan)
    if settings.plane == "inclined":
        velocity_z = geometry.slope_x * velocity_x + geometry.slope_y * velocity_y
    else:
        velocity_z = np.where(solved_cells, 0.0, np.nan)
    speed = np.sqrt(velocity_x**2 + velocity_y**2 + velocity_z**2)
    flux_x = np.where(solved_cells, flux_x, np.nan)
    flux_y = np.where(solved_cells, flux_y, np.nan)
    cell_viscosity = settings.viscosity(cell_temperature) * np.ones((ny, nx))
    width_flux = cell_density * permeability.opening * speed
    reynolds = 2.0 * width_flux / cell_viscosity
    cell_fields = {
        "velocity_x": velocity_x,
        "velocity_y": velocity_y,
        "velocity_z": velocity_z,
        "speed": speed,
        "mass_flux_x": flux_x,
        "mass_flux_y": flux_y,
        "mass_flux": width_flux,
        "density": np.where(solved_cells, cell_density, np.nan),
        "reynolds": reynolds,
    }
    if settings.fluid == "ideal_gas":
        sound = np.sqrt(settings.heat_capacity_ratio * settings.gas_constant * cell_temperature)
        cell_fields["mach"] = speed / sound

    inflow = float(injection[topology.inlet].sum())
    outflow = float(-injection[topology.outlet].sum())
    if not topology.percolating:  # dead ends only: the sums are round-off
        inflow = outflow = 0.0
    length, width = _reference_lengths(geometry, settings)
    drive = u_in - u_out
    viscosity_wall = float(settings.viscosity(wall))
    if settings.fluid == "ideal_gas":
        plate_factor = width * drive / (24.0 * viscosity_wall * settings.gas_constant * wall * length)
    else:
        plate_factor = density * width * drive / (12.0 * viscosity_wall * length)
    hydraulic = (max(inflow, 0.0) / plate_factor) ** (1.0 / 3.0)
    area = geometry.cell_area
    mean_vertical = float((geometry.e_z * area).sum() / area.sum())
    summary: dict[str, object] = {
        "inlet_pressure_Pa": float(inlet_pressure),
        "outlet_pressure_Pa": float(outlet_pressure),
        "mass_flow_kg_s": inflow,
        "mass_flow_outlet_kg_s": outflow,
        "mass_balance_error": abs(inflow - outflow) / abs(inflow) if inflow != 0.0 else 0.0,
        "mass_flow_per_width_kg_m_s": inflow / width,
        "hydraulic_opening_m": hydraulic,
        "parallel_plate_mass_flow_kg_s": plate_factor * mean_vertical**3,
        "flow_ratio_to_parallel_plates": (
            inflow / (plate_factor * mean_vertical**3) if mean_vertical > 0.0 else math.nan
        ),
        "bulk_reynolds": 2.0 * inflow / (viscosity_wall * width),
        "max_cell_reynolds": float(np.nanmax(reynolds)) if solved_cells.any() else 0.0,
        "max_speed_m_s": float(np.nanmax(speed)) if solved_cells.any() else 0.0,
        # how far the discrete potential leaves [outlet, inlet], per unit drop
        "potential_overshoot": overshoot,
    }
    if settings.fluid == "ideal_gas":
        summary["max_mach"] = float(np.nanmax(cell_fields["mach"])) if solved_cells.any() else 0.0
        summary["volume_flow_outlet_m3_s"] = (
            inflow * settings.gas_constant * wall / outlet_pressure
        )
    else:
        summary["density_kg_m3"] = density
        summary["volume_flow_m3_s"] = inflow / density
    if settings.thermal:
        assert settings.inlet_temperature is not None
        # Balance written for the excess temperature T - T_wall (no cancellation).
        boundary = topology.inlet | topology.outlet
        entering = np.where(boundary, np.clip(injection, 0.0, None), 0.0)
        leaving = np.where(boundary, np.clip(-injection, 0.0, None), 0.0)
        reservoir_excess = np.where(topology.inlet, settings.inlet_temperature - wall, 0.0)
        weights = leaving * topology.outlet
        mixed = wall + (
            float((weights * excess).sum() / weights.sum()) if weights.sum() > 0.0 else 0.0
        )
        heat = -float((exchange * excess).sum())
        carried = settings.heat_capacity * float(
            (leaving * excess).sum() - (entering * reservoir_excess).sum()
        )
        scale = settings.heat_capacity * abs(inflow) * abs(settings.inlet_temperature - wall)
        summary.update(
            {
                "inlet_temperature_K": float(settings.inlet_temperature),
                "outlet_mixing_temperature_K": mixed,
                "wall_heat_rate_W": heat,
                "energy_balance_error": abs(carried - heat) / scale if scale > 0.0 else 0.0,
                "thermal_iterations": int(iterations),
                "thermal_residual": float(residual),
                # distance over which the gas relaxes to the wall temperature
                "thermal_entry_length_m": (
                    length * settings.heat_capacity * abs(inflow) / float(exchange.sum())
                    if exchange.sum() > 0.0
                    else math.inf
                ),
            }
        )
        summary["volume_flow_outlet_m3_s"] = (
            inflow * settings.gas_constant * mixed / outlet_pressure
            if settings.fluid == "ideal_gas"
            else summary.get("volume_flow_m3_s")
        )
    return LCLCase(
        inlet_pressure=float(inlet_pressure),
        outlet_pressure=float(outlet_pressure),
        node_fields={"pressure": pressure_nodes, "temperature": temperature_out},
        cell_fields=cell_fields,
        summary=summary,
    )


def _weighted_mean(values: np.ndarray, weights: np.ndarray) -> float:
    total = float(weights.sum())
    return float((values * weights).sum() / total) if total > 0.0 else 0.0


def solve_lcl(
    x: np.ndarray,
    y: np.ndarray,
    zmin: np.ndarray,
    zmax: np.ndarray,
    settings: LCLSettings | None = None,
    *,
    base_directory: Path | None = None,
    castem_directory: Path | None = None,
    log: LogFunction | None = None,
) -> LCLResult:
    """Solve the local cubic law on a structured wall pair for every inlet pressure.

    ``base_directory`` resolves relative ``eta_table`` and ``castem_template``
    paths.  With ``backend = castem`` the Cast3M decks, inputs and logs are kept
    in ``castem_directory`` (a temporary folder when it is not given).
    """

    settings = (settings or LCLSettings()).validated()
    say = log or (lambda _message: None)
    started = time.perf_counter()
    geometry = build_geometry(
        x,
        y,
        zmin,
        zmax,
        refinement=settings.refinement,
        contact_threshold=settings.contact_threshold,
    )
    table = load_eta_table(settings, base_directory)
    if table is None and any(
        EtaExpression(text).uses_table
        for text in (settings.eta, settings.eta_x, settings.eta_y)
        if text.strip()
    ):
        raise ValueError("LCL: eta uses table() but eta_table is empty.")
    permeability = build_permeability(geometry, settings, table=table)
    # eta = 0 makes a cell impermeable: it joins the closed cells.
    eta_blocked = geometry.open_cells & (permeability.eta_x == 0.0) & (permeability.eta_y == 0.0)
    if eta_blocked.any():
        geometry = replace(geometry, open_cells=geometry.open_cells & ~eta_blocked)
    topology = _topology(geometry.open_cells, settings)
    ny, nx = geometry.shape
    say(
        f"[LCL] Grid {nx} x {ny} cells (refinement {geometry.refinement}), "
        f"{int(geometry.open_cells.sum())} open, plane = {settings.plane}, "
        f"opening = {settings.aperture}, eta = {settings.eta}\n"
    )

    solved_cells = geometry.open_cells & ~topology.isolated_cells
    solver = _PotentialSolver(
        geometry,
        topology,
        settings,
        solved_cells,
        castem_directory=castem_directory,
        base_directory=base_directory,
        log=say,
    )
    backend_report: dict[str, object] = {"name": "castem" if solver.use_castem else "python"}
    try:
        matrix, phi, unit_injection = solver.solve(
            permeability.k11, permeability.k12, permeability.k22, 1.0, 0.0
        )
        conductance_in = float(unit_injection[topology.inlet].sum())
        conductance_out = float(-unit_injection[topology.outlet].sum())
        if not topology.percolating:  # dead ends only: the sums are round-off
            conductance_in = conductance_out = 0.0
        if solver.use_castem:
            # Independent SciPy solve of the same matrix: the two backends must agree.
            reference_phi, reference_injection = _solve_dirichlet(matrix, topology, 1.0, 0.0)
            reference = float(reference_injection[topology.inlet].sum())
            backend_report.update(solver.castem_runs[0])
            backend_report["conductance_in_m3"] = backend_report.pop("conductance_in")
            backend_report["conductance_out_m3"] = backend_report.pop("conductance_out")
            backend_report.pop("conductance_from_potential", None)
            backend_report["python_conductance_m3"] = reference
            backend_report["relative_difference_to_python"] = (
                abs(conductance_in / reference - 1.0) if reference != 0.0 else 0.0
            )
            backend_report["max_potential_difference_to_python"] = float(
                np.nanmax(np.abs(phi - reference_phi))
            )
            say(
                "[LCL] Cast3M against the built-in solver: conductance differs by "
                f"{backend_report['relative_difference_to_python']:.2e}, potential by "
                f"{backend_report['max_potential_difference_to_python']:.2e}\n"
            )
        unit = (phi, unit_injection)

        cases = []
        for pressure in settings.inlet_pressures:
            case = _solve_case(
                geometry,
                permeability,
                topology,
                settings,
                pressure,
                None if settings.thermal else unit,
                solver,
            )
            cases.append(case)
            say(
                f"[LCL] P_in = {pressure:.6g} Pa: mass flow = "
                f"{case.summary['mass_flow_kg_s']:.6e} kg/s, hydraulic opening = "
                f"{case.summary['hydraulic_opening_m'] * 1e6:.4g} um, "
                f"bulk Re = {case.summary['bulk_reynolds']:.4g}\n"
            )
        if solver.use_castem:
            backend_report["solves"] = len(solver.castem_runs)
    finally:
        solver.close()

    area = geometry.cell_area
    open_area = area * geometry.open_cells
    length, width = _reference_lengths(geometry, settings)
    eta_open = permeability.eta_x[geometry.open_cells]
    warnings: list[str] = []
    if not topology.percolating:
        warnings.append("No open path connects the inlet to the outlet: the mass flow is zero.")
    if geometry.clipped_nodes:
        warnings.append(
            f"{geometry.clipped_nodes} node(s) had zmax below zmin; their gap was set to zero."
        )
    if topology.isolated_cells.any():
        warnings.append(
            f"{int(topology.isolated_cells.sum())} open cell(s) touch neither the inlet nor the "
            "outlet and were left out of the solution."
        )
    if eta_blocked.any():
        warnings.append(
            f"eta is zero on {int(eta_blocked.sum())} open cell(s): they are treated as closed."
        )
    if topology.percolating and not topology.edge_percolating:
        warnings.append(
            "The inlet and the outlet are joined only through open cells that touch at a "
            "corner: the computed flow passes through point connections and is a "
            "discretisation artefact. Raise the refinement."
        )
    elif topology.corner_junctions:
        warnings.append(
            f"{topology.corner_junctions} pair(s) of open cells touch only at a corner (narrow "
            "passes between contact points): the flow through them is poorly resolved. Raise "
            "the refinement to check its weight."
        )
    worst_overshoot = max(
        (float(case.summary["potential_overshoot"]) for case in cases), default=0.0
    )
    if worst_overshoot > 1.0e-3:
        warnings.append(
            f"The discrete pressure field leaves the range of the boundary pressures by "
            f"{100.0 * worst_overshoot:.2g} % of the drop (anisotropic tensor on a coarse "
            "grid). Raise the refinement."
        )
    worst_energy = max(
        (float(case.summary.get("energy_balance_error", 0.0)) for case in cases), default=0.0
    )
    if worst_energy > 1.0e-6:
        warnings.append(f"The energy balance closes to {worst_energy:.1e} only.")
    if eta_open.size and max(float(permeability.eta_x.max()), float(permeability.eta_y.max())) > 1.0:
        warnings.append("eta exceeds 1 on part of the crack: the law is enhanced there.")
    if settings.backend == "castem" and not solver.use_castem:
        warnings.append("Cast3M was not run: there is no connected path to solve.")
    if float(backend_report.get("relative_difference_to_python", 0.0)) > 1.0e-6:
        warnings.append(
            "Cast3M and the built-in solver differ by more than 1e-6 on the conductance."
        )
    if settings.thermal and topology.percolating:
        step = float((geometry.dx if settings.flow_axis == 0 else geometry.dy).max())
        entry = min(float(case.summary["thermal_entry_length_m"]) for case in cases)
        if entry < step:
            warnings.append(
                f"Thermal entry length {entry * 1e3:.3g} mm is shorter than the cell size "
                f"{step * 1e3:.3g} mm: the gas reaches the wall temperature inside the first "
                "cell row (raise the refinement to resolve the entry region)."
            )
    worst_reynolds = max((float(case.summary["bulk_reynolds"]) for case in cases), default=0.0)
    if worst_reynolds > 300.0:
        warnings.append(
            f"Bulk Reynolds number up to {worst_reynolds:.3g}: the cubic law neglects inertia "
            "and overestimates the flow as Re grows."
        )
    worst_mach = max((float(case.summary.get("max_mach", 0.0)) for case in cases), default=0.0)
    if worst_mach > 0.3:
        warnings.append(
            f"Local Mach number up to {worst_mach:.3g}: the law neglects gas acceleration."
        )
    summary: dict[str, object] = {
        "model": {
            "plane": settings.plane,
            "aperture": settings.aperture,
            "eta": settings.eta,
            "eta_x": settings.eta_x or settings.eta,
            "eta_y": settings.eta_y or settings.eta,
            "eta_table": settings.eta_table,
            "fluid": settings.fluid,
            "thermal_coupling": settings.thermal,
            "flow_direction": settings.flow_direction,
        },
        "backend": backend_report,
        "grid": {
            "cells_x": int(nx),
            "cells_y": int(ny),
            "refinement": int(geometry.refinement),
            "source_points": [int(geometry.source_shape[1]), int(geometry.source_shape[0])],
            "open_cells": int(geometry.open_cells.sum()),
            "closed_cells": int((~geometry.open_cells).sum()),
            "isolated_cells": int(topology.isolated_cells.sum()),
            "eta_blocked_cells": int(eta_blocked.sum()),
            "corner_junctions": int(topology.corner_junctions),
            "edge_percolating": bool(topology.edge_percolating),
            "closed_nodes": int(geometry.closed_nodes.sum()),
            "open_area_fraction": float(open_area.sum() / area.sum()),
            "contact_threshold_m": float(geometry.contact_threshold),
            "percolating": bool(topology.percolating),
        },
        "geometry": {
            "length_m": length,
            "width_m": width,
            "mean_vertical_opening_m": _weighted_mean(geometry.e_z, area),
            "mean_normal_gap_m": _weighted_mean(geometry.e_n, area),
            "mean_vertical_opening_open_m": _weighted_mean(geometry.e_z, open_area),
            "mean_normal_gap_open_m": _weighted_mean(geometry.e_n, open_area),
            "rms_slope": float(
                math.sqrt(_weighted_mean(geometry.slope_x**2 + geometry.slope_y**2, area))
            ),
            "max_slope": float(np.hypot(geometry.slope_x, geometry.slope_y).max()),
            "mid_surface_area_ratio": _weighted_mean(geometry.metric_root, area),
        },
        "eta": {
            "min": float(eta_open.min()) if eta_open.size else 0.0,
            "max": float(eta_open.max()) if eta_open.size else 0.0,
            "mean": _weighted_mean(permeability.eta_x, open_area),
            "anisotropic": bool(not np.array_equal(permeability.eta_x, permeability.eta_y)),
        },
        "conductance_m3": conductance_in,
        "conductance_balance_error": (
            abs(conductance_in - conductance_out) / abs(conductance_in)
            if conductance_in != 0.0
            else 0.0
        ),
        "geometric_hydraulic_opening_m": (
            (12.0 * max(conductance_in, 0.0) * length / width) ** (1.0 / 3.0)
        ),
        "cases": [case.summary for case in cases],
        "warnings": warnings,
        "solve_seconds": time.perf_counter() - started,
    }
    for message in warnings:
        say(f"[LCL] Warning: {message}\n")
    return LCLResult(
        settings=settings,
        geometry=geometry,
        permeability=permeability,
        cases=cases,
        summary=summary,
        eta_table=table,
    )


def solve_surface(
    surface: object,
    settings: LCLSettings | None = None,
    *,
    base_directory: Path | None = None,
    log: LogFunction | None = None,
) -> LCLResult:
    """``solve_lcl`` on any object with ``x``, ``y``, ``zmin`` and ``zmax`` arrays."""

    return solve_lcl(
        surface.x,
        surface.y,
        surface.zmin,
        surface.zmax,
        settings,
        base_directory=base_directory,
        log=log,
    )


def grid_convergence(
    x: np.ndarray,
    y: np.ndarray,
    zmin: np.ndarray,
    zmax: np.ndarray,
    settings: LCLSettings | None = None,
    *,
    levels: Sequence[int] = (1, 2, 4),
    base_directory: Path | None = None,
) -> dict[str, object]:
    """Conductance against bilinear in-plane refinement, with a Richardson estimate.

    The apparent order and the extrapolated conductance are reported when the
    three finest levels double each time and converge monotonically.
    """

    settings = (settings or LCLSettings()).validated()
    rows = []
    for level in levels:
        result = solve_lcl(
            x,
            y,
            zmin,
            zmax,
            replace(settings, refinement=int(level) * settings.refinement),
            base_directory=base_directory,
        )
        rows.append(
            {
                "refinement": int(level) * settings.refinement,
                "cells": int(result.geometry.e_z.size),
                "conductance_m3": float(result.summary["conductance_m3"]),
                "hydraulic_opening_m": float(result.summary["geometric_hydraulic_opening_m"]),
            }
        )
    for previous, row in zip(rows, rows[1:]):
        row["change_from_previous"] = (
            row["conductance_m3"] / previous["conductance_m3"] - 1.0
            if previous["conductance_m3"] != 0.0
            else None
        )
    report: dict[str, object] = {"levels": rows, "apparent_order": None, "extrapolated_conductance_m3": None}
    if len(rows) >= 3:
        coarse, medium, fine = (row["conductance_m3"] for row in rows[-3:])
        ratios = [rows[-2]["refinement"] / rows[-3]["refinement"], rows[-1]["refinement"] / rows[-2]["refinement"]]
        first, second = medium - coarse, fine - medium
        if ratios == [2.0, 2.0] and first != 0.0 and second != 0.0 and first / second > 1.0:
            order = math.log(first / second) / math.log(2.0)
            extrapolated = fine + second / (2.0**order - 1.0)
            report["apparent_order"] = order
            report["extrapolated_conductance_m3"] = extrapolated
            report["estimated_error_of_finest"] = (
                abs(fine / extrapolated - 1.0) if extrapolated != 0.0 else None
            )
    return report


# --------------------------------------------------------------------------- export
GEOMETRY_NODE_FIELDS = ("z_lower", "z_upper", "z_mid")
GEOMETRY_CELL_FIELDS = (
    "e_z",
    "e_n",
    "slope_x",
    "slope_y",
    "eta_x",
    "eta_y",
    "K11",
    "K12",
    "K22",
    "open",
)


def geometry_fields(result: LCLResult) -> dict[str, np.ndarray]:
    """Load-independent node and cell arrays, by the names used in the result file."""

    geometry, permeability = result.geometry, result.permeability
    return {
        "z_lower": geometry.zmin,
        "z_upper": geometry.zmax,
        "z_mid": geometry.z_mid,
        "e_z": geometry.e_z,
        "e_n": geometry.e_n,
        "slope_x": geometry.slope_x,
        "slope_y": geometry.slope_y,
        "eta_x": permeability.eta_x,
        "eta_y": permeability.eta_y,
        "K11": permeability.k11,
        "K12": permeability.k12,
        "K22": permeability.k22,
        "open": geometry.open_cells.astype(np.uint8),
    }


def _previous_outputs(directory: Path) -> list[Path]:
    names = [RESULT_FILE, SUMMARY_FILE, FLOW_CURVE_FILE, CASTEM_FOLDER]
    previous = [directory / name for name in names if (directory / name).exists()]
    return previous + sorted(directory.glob("lcl_field_*.csv")) + sorted(directory.glob("lcl_*.png"))


def _archive_existing(
    directory: Path, log: LogFunction, *, keep: tuple[str, ...] = ()
) -> Path | None:
    """Move earlier LCL outputs of ``directory`` into a time-stamped subfolder."""

    previous = [path for path in _previous_outputs(directory) if path.name not in keep]
    if not previous:
        return None
    target = directory / "_previous_lcl_runs" / datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    target.mkdir(parents=True, exist_ok=False)
    for path in previous:
        try:
            shutil.move(str(path), str(target / path.name))
        except OSError as exc:
            # Typically Windows: the file is open in a viewer or a spreadsheet.
            raise OSError(
                f"LCL: the earlier result {path.name} in {directory} could not be set aside "
                f"({exc.strerror or exc}). Close it if it is open in another program, "
                "or choose another output folder."
            ) from exc
    log(f"[LCL] Archived {len(previous)} earlier output file(s) to {target}\n")
    return target


def prepare_output_directory(
    directory: Path,
    settings: LCLSettings,
    *,
    log: LogFunction | None = None,
) -> None:
    """Create ``directory`` and set earlier LCL outputs aside (or refuse to overwrite them)."""

    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    if not _previous_outputs(directory):
        return
    if not settings.archive_existing:
        raise FileExistsError(
            f"LCL: {directory} already holds LCL results and archive_existing is false."
        )
    _archive_existing(directory, log or (lambda _message: None))


def write_results(
    result: LCLResult,
    directory: Path,
    *,
    log: LogFunction | None = None,
) -> dict[str, str]:
    """Write the HDF5 result file, the JSON summary, the flow curve and optional CSV/PNG files."""

    import h5py

    say = log or (lambda _message: None)
    settings = result.settings
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    existing = [directory / name for name in (RESULT_FILE, SUMMARY_FILE, FLOW_CURVE_FILE)]
    if any(path.exists() for path in existing):
        # The Cast3M folder of the run being written is kept; only result files move.
        if not settings.archive_existing:
            raise FileExistsError(
                f"LCL: {directory} already holds LCL results and archive_existing is false."
            )
        _archive_existing(directory, say, keep=(CASTEM_FOLDER,))

    files: dict[str, str] = {}
    geometry = result.geometry
    result_path = directory / RESULT_FILE
    temporary = result_path.with_suffix(".h5.tmp")
    with h5py.File(temporary, "w") as handle:
        handle.attrs["format"] = RESULT_FORMAT
        handle.attrs["version"] = RESULT_VERSION
        handle.attrs["settings"] = json.dumps(settings_to_mapping(settings))
        handle.attrs["summary"] = json.dumps(result.summary)
        group = handle.create_group("geometry")
        group.create_dataset("x_nodes", data=geometry.x)
        group.create_dataset("y_nodes", data=geometry.y)
        group.attrs["refinement"] = geometry.refinement
        group.attrs["contact_threshold"] = geometry.contact_threshold
        group.attrs["source_shape"] = np.asarray(geometry.source_shape, dtype=np.int64)
        group.attrs["clipped_nodes"] = geometry.clipped_nodes
        for name, values in geometry_fields(result).items():
            group.create_dataset(name, data=values, compression="gzip", compression_opts=4)
        group.create_dataset(
            "opening", data=result.permeability.opening, compression="gzip", compression_opts=4
        )
        if result.eta_table is not None:
            stored = group.create_dataset(
                "eta_table",
                data=np.column_stack((result.eta_table.opening, result.eta_table.eta)),
            )
            stored.attrs["source"] = str(result.eta_table.source)
        cases = handle.create_group("cases")
        for index, case in enumerate(result.cases):
            item = cases.create_group(f"{index:04d}")
            item.attrs["inlet_pressure"] = case.inlet_pressure
            item.attrs["outlet_pressure"] = case.outlet_pressure
            item.attrs["summary"] = json.dumps(case.summary)
            for name, values in {**case.node_fields, **case.cell_fields}.items():
                item.create_dataset(name, data=values, compression="gzip", compression_opts=4)
    temporary.replace(result_path)
    files["results"] = str(result_path)

    summary_path = directory / SUMMARY_FILE
    payload = {
        "format": RESULT_FORMAT,
        "version": RESULT_VERSION,
        "settings": settings_to_mapping(settings),
        **result.summary,
    }
    summary_path.write_text(strict_json_dumps(payload, indent=2) + "\n", encoding="utf-8")
    files["summary"] = str(summary_path)

    curve_path = directory / FLOW_CURVE_FILE
    columns = [
        "inlet_pressure_Pa",
        "outlet_pressure_Pa",
        "mass_flow_kg_s",
        "mass_flow_per_width_kg_m_s",
        "hydraulic_opening_m",
        "parallel_plate_mass_flow_kg_s",
        "flow_ratio_to_parallel_plates",
        "bulk_reynolds",
        "max_speed_m_s",
        "mass_balance_error",
    ]
    lines = [",".join(columns)]
    for case in result.cases:
        lines.append(",".join(f"{float(case.summary[name]):.12g}" for name in columns))
    curve_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    files["flow_curve"] = str(curve_path)

    if settings.write_csv:
        last = result.cases[-1]
        matrices = {
            "x_nodes": np.meshgrid(geometry.x, geometry.y)[0],
            "y_nodes": np.meshgrid(geometry.x, geometry.y)[1],
            "x_cells": np.meshgrid(geometry.x_cells, geometry.y_cells)[0],
            "y_cells": np.meshgrid(geometry.x_cells, geometry.y_cells)[1],
            **{name: values for name, values in geometry_fields(result).items() if name != "open"},
            **last.node_fields,
            **last.cell_fields,
        }
        for name, values in matrices.items():
            path = directory / f"lcl_field_{name}.csv"
            np.savetxt(path, values, delimiter=",", fmt="%.10g")
        files["csv_fields"] = str(directory / "lcl_field_*.csv")
        say(
            f"[LCL] Wrote {len(matrices)} CSV matrices for P_in = {last.inlet_pressure:.6g} Pa "
            "(the last load)\n"
        )

    if settings.write_figures:
        from dem_crack_mesher.flow.lcl_postprocess import save_standard_figures

        for key, path in save_standard_figures(result, directory, dpi=settings.figure_dpi).items():
            files[f"figure_{key}"] = str(path)

    result.exported_files = files
    say(f"[LCL] Results written to {directory}\n")
    return files


def load_results(path: Path) -> LCLResult:
    """Read a result file (or the folder holding ``lcl_results.h5``) back into memory."""

    import h5py

    path = Path(path)
    if path.is_dir():
        path = path / RESULT_FILE
    if not path.is_file():
        raise FileNotFoundError(f"No LCL result file at {path}")
    with h5py.File(path, "r") as handle:
        if handle.attrs.get("format") != RESULT_FORMAT:
            raise ValueError(f"{path} is not an LCL result file of this tool.")
        if int(handle.attrs.get("version", 0)) > RESULT_VERSION:
            raise ValueError(f"{path} was written by a newer version of the LCL solver.")
        settings = settings_from_mapping(json.loads(handle.attrs["settings"]))
        summary = json.loads(handle.attrs["summary"])
        group = handle["geometry"]
        eta_table = None
        if "eta_table" in group:
            stored = np.asarray(group["eta_table"], dtype=float)
            source = group["eta_table"].attrs.get("source", "")
            source = source.decode() if isinstance(source, bytes) else str(source)
            eta_table = EtaTable(stored[:, 0], stored[:, 1], source=source)
        geometry = LCLGeometry(
            x=group["x_nodes"][...],
            y=group["y_nodes"][...],
            zmin=group["z_lower"][...],
            zmax=group["z_upper"][...],
            e_z=group["e_z"][...],
            e_n=group["e_n"][...],
            slope_x=group["slope_x"][...],
            slope_y=group["slope_y"][...],
            open_cells=group["open"][...].astype(bool),
            refinement=int(group.attrs["refinement"]),
            contact_threshold=float(group.attrs["contact_threshold"]),
            source_shape=tuple(int(item) for item in group.attrs["source_shape"]),
            clipped_nodes=int(group.attrs["clipped_nodes"]),
        )
        permeability = Permeability(
            k11=group["K11"][...],
            k12=group["K12"][...],
            k22=group["K22"][...],
            eta_x=group["eta_x"][...],
            eta_y=group["eta_y"][...],
            opening=group["opening"][...],
        )
        cases = []
        for name in sorted(handle["cases"]):
            item = handle["cases"][name]
            node_fields = {}
            cell_fields = {}
            for key in item:
                values = item[key][...]
                (node_fields if values.shape == geometry.zmin.shape else cell_fields)[key] = values
            cases.append(
                LCLCase(
                    inlet_pressure=float(item.attrs["inlet_pressure"]),
                    outlet_pressure=float(item.attrs["outlet_pressure"]),
                    node_fields=node_fields,
                    cell_fields=cell_fields,
                    summary=json.loads(item.attrs["summary"]),
                )
            )
    return LCLResult(
        settings=settings,
        geometry=geometry,
        permeability=permeability,
        cases=cases,
        summary=summary,
        exported_files={"results": str(path)},
        eta_table=eta_table,
    )


def run_lcl(
    surface: object,
    settings: LCLSettings | None,
    workdir: Path,
    *,
    base_directory: Path | None = None,
    log: LogFunction | None = None,
) -> LCLResult:
    """Solve on ``surface`` and write the outputs under ``workdir / output_directory``."""

    settings = (settings or LCLSettings()).validated()
    target = Path(settings.output_directory).expanduser()
    if not target.is_absolute():
        target = Path(workdir) / target
    prepare_output_directory(target, settings, log=log)
    result = solve_lcl(
        surface.x,
        surface.y,
        surface.zmin,
        surface.zmax,
        settings,
        base_directory=base_directory,
        castem_directory=target / CASTEM_FOLDER if settings.backend == "castem" else None,
        log=log,
    )
    write_results(result, target, log=log)
    return result


def result_summary(result: LCLResult) -> dict[str, object]:
    """Compact dictionary for run reports."""

    return {
        "success": True,
        "output_directory": str(Path(result.exported_files["results"]).parent)
        if "results" in result.exported_files
        else None,
        "backend": result.summary["backend"],
        "plane": result.settings.plane,
        "aperture": result.settings.aperture,
        "eta": result.settings.eta,
        "conductance_m3": result.summary["conductance_m3"],
        "geometric_hydraulic_opening_m": result.summary["geometric_hydraulic_opening_m"],
        "cases": [
            {
                "inlet_pressure_Pa": case.summary["inlet_pressure_Pa"],
                "mass_flow_kg_s": case.summary["mass_flow_kg_s"],
                "hydraulic_opening_m": case.summary["hydraulic_opening_m"],
                "bulk_reynolds": case.summary["bulk_reynolds"],
            }
            for case in result.cases
        ],
        "warnings": result.summary["warnings"],
        "exported_files": dict(result.exported_files),
    }


# --------------------------------------------------------------------------- command line
def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Local cubic law flow on a four-CSV crack surface (x, y, zmin, zmax)."
    )
    parser.add_argument("x_csv", type=Path)
    parser.add_argument("y_csv", type=Path)
    parser.add_argument("zmin_csv", type=Path)
    parser.add_argument("zmax_csv", type=Path)
    parser.add_argument(
        "--ini",
        type=Path,
        help="INI file whose [lcl] section holds the options (same keys as the headless runner)",
    )
    parser.add_argument(
        "--set",
        dest="overrides",
        action="append",
        default=[],
        metavar="KEY=VALUE",
        help="override one [lcl] option, e.g. --set plane=projected --set eta='min(1,(e/1e-4)**1.5)'",
    )
    parser.add_argument(
        "--workdir", type=Path, default=Path.cwd(), help="folder that receives output_directory"
    )
    parser.add_argument(
        "--convergence",
        default="",
        metavar="LEVELS",
        help="also report the conductance at these refinement levels, e.g. 1,2,4",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        values: dict[str, object] = {}
        base_directory = Path.cwd()
        if args.ini is not None:
            from configparser import ConfigParser

            parser = ConfigParser(interpolation=None, inline_comment_prefixes=("#", ";"))
            with args.ini.open("r", encoding="utf-8-sig") as stream:
                parser.read_file(stream)
            if not parser.has_section("lcl"):
                raise ValueError(f"{args.ini} has no [lcl] section.")
            values.update(dict(parser["lcl"]))
            base_directory = args.ini.resolve().parent
        for item in args.overrides:
            key, separator, value = item.partition("=")
            if not separator:
                raise ValueError(f"--set expects KEY=VALUE, got {item!r}.")
            values[key.strip()] = value.strip()
        settings = settings_from_mapping(values)
        from dem_crack_mesher.mesh.python_hole_interpolation import load_surface_csvs

        x, y, zmin, zmax = load_surface_csvs(args.x_csv, args.y_csv, args.zmin_csv, args.zmax_csv)
        surface = type("Surface", (), {"x": x, "y": y, "zmin": zmin, "zmax": zmax})()
        result = run_lcl(
            surface,
            settings,
            args.workdir,
            base_directory=base_directory,
            log=lambda message: print(message, end=""),
        )
        report = result_summary(result)
        if args.convergence.strip():
            levels = [int(item) for item in args.convergence.split(",") if item.strip()]
            report["grid_convergence"] = grid_convergence(
                x, y, zmin, zmax, settings, levels=levels, base_directory=base_directory
            )
        print(strict_json_dumps(report, indent=2))
        return 0
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
