"""The "LCL flow" tab of the Workbench and the LCL post-processing window.

Everything that can be decided without Tk lives in module-level functions
(``form_defaults``, ``form_from_settings``, ``settings_from_form``), so the
form logic is tested on machines without a display.  The panel never blocks
the interface: surfaces are built and solved in a worker thread and reported
back through a queue, like the characterization tab.
"""

from __future__ import annotations

import queue
import re
import threading
import tkinter as tk
from collections.abc import Iterator
from configparser import ConfigParser
from contextlib import contextmanager
from dataclasses import fields
from pathlib import Path
from tkinter import filedialog, messagebox, ttk
from typing import Any, Callable, Mapping

import numpy as np

from dem_crack_mesher.flow import lcl_postprocess as post
from dem_crack_mesher.flow.lcl_castem import find_castem
from dem_crack_mesher.flow.lcl_flow import (
    ETA_VARIABLES,
    RESULT_FILE,
    SUPPORTED_APERTURES,
    SUPPORTED_FLOW_DIRECTIONS,
    SUPPORTED_FLUIDS,
    SUPPORTED_PLANES,
    SUPPORTED_VISCOSITY_MODELS,
    LCLGeometry,
    LCLResult,
    LCLSettings,
    build_geometry,
    grid_convergence,
    load_eta_table,
    load_results,
    run_lcl,
    settings_from_mapping,
    settings_to_mapping,
)

ETA_MODES = ("constant", "power law", "expression", "table")
ETA_MODE_NOTES = {
    "constant": "One factor for the whole crack: K = eta * K_LCL.",
    "power law": "eta = min(1, (e / e0)^n): the law is reduced where the crack is narrow.",
    "expression": "Any function of the opening; e is in metres, e_um in micrometres.",
    "table": "Two-column file: opening (m), eta. Linear interpolation, end values held.",
}
PLOT_KINDS = (
    "Field map",
    "3D mid-surface",
    "Profiles along the flow",
    "Flow curve",
    "Overview (P, T, v, e)",
    "Modification factor eta(e)",
)
BACKEND_LABELS = {"python": "Built-in solver (Python)", "castem": "Cast3M"}

# Settings shown as plain text fields; the others are composed or kept as loaded.
_TEXT_KEYS = (
    "output_directory",
    "castem_version",
    "plane",
    "aperture",
    "eta_x",
    "eta_y",
    "eta_table",
    "fluid",
    "inlet_pressure",
    "outlet_pressure",
    "temperature",
    "dynamic_viscosity",
    "viscosity_model",
    "gas_constant",
    "flow_direction",
    "refinement",
    "contact_threshold",
    "backend",
)
_BOOLEAN_KEYS = ("write_csv", "write_figures")
_REQUIRED = {
    "inlet_pressure": "Inlet pressure",
    "outlet_pressure": "Outlet pressure",
    "temperature": "Wall temperature",
    "dynamic_viscosity": "Dynamic viscosity",
    "gas_constant": "Gas constant",
    "refinement": "Refinement",
    "contact_threshold": "Contact threshold",
    "output_directory": "Output folder",
    "castem_version": "Cast3M version",
}
_NUMBER = r"([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)"
_POWER_LAW = re.compile(
    rf"^min\(\s*1(?:\.0*)?\s*,\s*\(\s*e_um\s*/\s*{_NUMBER}\s*\)\s*\*\*\s*{_NUMBER}\s*\)$"
)


# --------------------------------------------------------------------------- form logic
def form_from_settings(settings: LCLSettings) -> dict[str, Any]:
    """The values shown in the panel for ``settings``."""

    mapping = settings_to_mapping(settings)
    form: dict[str, Any] = {key: mapping[key] for key in _TEXT_KEYS}
    form.update({key: bool(getattr(settings, key)) for key in _BOOLEAN_KEYS})
    form["density"] = "" if settings.density is None else repr(settings.density)
    form["thermal"] = settings.inlet_temperature is not None
    form["inlet_temperature"] = (
        repr(settings.inlet_temperature)
        if settings.inlet_temperature is not None
        else repr(settings.temperature)
    )
    form["anisotropic"] = bool(settings.eta_x.strip() or settings.eta_y.strip())
    eta = settings.eta.strip()
    form.update(
        {
            "eta_mode": "expression",
            "eta_constant": "1.0",
            "eta_e0_um": "100",
            "eta_exponent": "1",
            "eta_expression": eta,
        }
    )
    power = _POWER_LAW.match(eta)
    try:
        float(eta)
    except ValueError:
        if power is not None:
            form.update(
                {"eta_mode": "power law", "eta_e0_um": power.group(1), "eta_exponent": power.group(2)}
            )
        elif eta.replace(" ", "") == "table(e)":
            form["eta_mode"] = "table"
    else:
        form.update({"eta_mode": "constant", "eta_constant": eta})
    return form


def form_defaults() -> dict[str, Any]:
    return form_from_settings(LCLSettings())


def compose_eta(form: Mapping[str, Any]) -> str:
    """The ``eta`` expression described by the eta controls of the form."""

    mode = str(form["eta_mode"])
    if mode == "constant":
        text = str(form["eta_constant"]).strip()
        try:
            float(text)
        except ValueError as exc:
            raise ValueError(
                f"LCL: constant eta = {text!r} is not a number (use the expression mode "
                "for a formula)."
            ) from exc
        return text
    if mode == "power law":
        try:
            reference = float(str(form["eta_e0_um"]).strip())
            exponent = float(str(form["eta_exponent"]).strip())
        except ValueError as exc:
            raise ValueError("LCL: the power law needs numeric e0 (um) and n.") from exc
        if not (np.isfinite(reference) and reference > 0.0 and np.isfinite(exponent)):
            raise ValueError("LCL: the power law needs e0 > 0 um and a finite exponent n.")
        if exponent < 0.0:
            raise ValueError("LCL: the power-law exponent n must be >= 0.")
        return f"min(1, (e_um/{reference:.12g})**{exponent:.12g})"
    if mode == "table":
        return "table(e)"
    if mode == "expression":
        return str(form["eta_expression"]).strip()
    raise ValueError(f"LCL: unknown eta mode {mode!r}.")


def settings_from_form(
    form: Mapping[str, Any], extra: Mapping[str, str] | None = None
) -> LCLSettings:
    """Validated settings from the panel values.

    ``extra`` carries the options the panel does not show (they come from a
    loaded settings file and are written back unchanged).
    """

    for key, label in _REQUIRED.items():
        if not str(form[key]).strip():
            raise ValueError(f"LCL: {label} is empty.")
    mapping: dict[str, str] = dict(extra or {})
    for key in _TEXT_KEYS:
        mapping[key] = str(form[key]).strip()
    for key in _BOOLEAN_KEYS:
        mapping[key] = "true" if form[key] else "false"
    mapping["eta"] = compose_eta(form)
    if not form["anisotropic"]:
        mapping["eta_x"] = mapping["eta_y"] = ""
    expressions = (mapping["eta"], mapping["eta_x"], mapping["eta_y"])
    if not any("table(" in text.replace(" ", "") for text in expressions):
        mapping["eta_table"] = ""
    elif not mapping["eta_table"]:
        raise ValueError("LCL: select the eta table file.")
    mapping["density"] = str(form["density"]).strip() or "auto"
    if form["thermal"]:
        if not str(form["inlet_temperature"]).strip():
            raise ValueError("LCL: Inlet temperature is empty.")
        mapping["inlet_temperature"] = str(form["inlet_temperature"]).strip()
    else:
        mapping["inlet_temperature"] = "auto"
    return settings_from_mapping(mapping)


def hidden_options(settings: LCLSettings) -> dict[str, str]:
    """The options of ``settings`` that the panel keeps but does not show."""

    shown = set(_TEXT_KEYS) | set(_BOOLEAN_KEYS) | {"eta", "density", "inlet_temperature"}
    mapping = settings_to_mapping(settings)
    return {item.name: mapping[item.name] for item in fields(LCLSettings) if item.name not in shown}


def read_settings_file(path: Path) -> LCLSettings:
    """Settings from the ``[lcl]`` section of an INI file (a headless run file works too)."""

    parser = ConfigParser(interpolation=None, inline_comment_prefixes=("#", ";"))
    with Path(path).open("r", encoding="utf-8-sig") as stream:
        parser.read_file(stream)
    if not parser.has_section("lcl"):
        raise ValueError(f"{Path(path).name} has no [lcl] section.")
    values = dict(parser["lcl"])
    table = str(values.get("eta_table", "")).strip()
    if table and not Path(table).expanduser().is_absolute():
        candidate = Path(path).resolve().parent / table
        if candidate.is_file():
            values["eta_table"] = str(candidate)
    return settings_from_mapping(values)


def write_settings_file(path: Path, settings: LCLSettings) -> None:
    parser = ConfigParser(interpolation=None)
    parser["lcl"] = {"enabled": "true", **settings_to_mapping(settings)}
    with Path(path).open("w", encoding="utf-8") as stream:
        stream.write("# Local cubic law settings (dem-crack-surface-mesher)\n")
        parser.write(stream)


def result_directory(settings: LCLSettings, workdir: Path) -> Path:
    target = Path(settings.output_directory).expanduser()
    return target if target.is_absolute() else Path(workdir) / target


def open_path(path: Path) -> None:
    """Open a file or folder with the desktop's default application."""

    try:
        from dem_crack_mesher.runtime.platform_runtime import open_with_default_application
    except ImportError:  # Windows checkout
        import os

        os.startfile(str(path))  # type: ignore[attr-defined]
        return
    open_with_default_application(Path(path))


def _cancel_job(widget: tk.Misc, job: str | None) -> None:
    """Cancel an ``after`` job; a job that already ran or was cancelled is ignored."""

    if job is None:
        return
    try:
        widget.after_cancel(job)
    except Exception:
        pass


def _cancel_idle_draw(canvas: Any) -> None:
    """Drop a pending TkAgg idle draw, which must not fire on a destroyed widget."""

    job = getattr(canvas, "_idle_draw_id", None)
    if job:
        try:
            canvas.get_tk_widget().after_cancel(job)
        except Exception:
            pass


def _colors(widget: tk.Misc) -> dict[str, str]:
    defaults = {
        "surface": "#f4f7fb",
        "card": "#ffffff",
        "ink": "#10233f",
        "muted": "#5d6d82",
        "line": "#d8e1ec",
        "danger": "#b42318",
        "success": "#087e6b",
    }
    return {**defaults, **getattr(widget.winfo_toplevel(), "COLORS", {})}


class _Tooltip:
    def __init__(self, widget: tk.Misc, text: str) -> None:
        self.widget = widget
        self.text = text
        self.window: tk.Toplevel | None = None
        widget.bind("<Enter>", self._show, add="+")
        widget.bind("<Leave>", self._hide, add="+")

    def _show(self, _event=None) -> None:
        if self.window is not None:
            return
        self.window = tk.Toplevel(self.widget)
        self.window.wm_overrideredirect(True)
        self.window.wm_geometry(
            f"+{self.widget.winfo_rootx() + 16}+{self.widget.winfo_rooty() + 24}"
        )
        ttk.Label(self.window, text=self.text, padding=7, justify="left", wraplength=420).pack()

    def _hide(self, _event=None) -> None:
        if self.window is not None:
            self.window.destroy()
            self.window = None


# --------------------------------------------------------------------------- panel
class LCLPanel(ttk.Frame):
    """Embedded local-cubic-law workspace: model, fluid, solver, run and results."""

    def __init__(
        self,
        parent: tk.Misc,
        *,
        surface_source: Callable[[], Any],
        workdir_provider: Callable[[], Path],
        castem_version_provider: Callable[[], str] | None = None,
        log: Callable[[str], None] | None = None,
    ) -> None:
        super().__init__(parent, style="Scientific.TFrame")
        self.colors = _colors(self)
        self.surface_source = surface_source
        self.workdir_provider = workdir_provider
        self.castem_version_provider = castem_version_provider
        self.host_log = log
        self.worker: threading.Thread | None = None
        self.messages: queue.Queue[tuple[str, Any]] = queue.Queue()
        self.last_result: LCLResult | None = None
        self.last_directory: Path | None = None
        self.post_window: LCLPostWindow | None = None
        self._openings: dict[str, np.ndarray] = {}
        self._preview_job: str | None = None
        self._poll_job: str | None = None
        self._loading = False
        self._extra = hidden_options(LCLSettings())
        # Cast3M launchers by version, looked up off the Tk thread: finding a
        # Linux Cast3M in WSL can take seconds, or a minute when WSL is busy.
        self._castem_found: dict[str, Path | None] = {}
        self._castem_lookups: dict[str, tuple[threading.Thread, list[Path | None]]] = {}
        self._castem_job: str | None = None
        self._build_variables()
        self._build_interface()
        self._refresh_states()
        self._schedule_preview()
        self._poll_job = self.after(100, self._poll_worker)

    def destroy(self) -> None:
        """Cancel the timers of the panel before its widgets go away."""

        _cancel_job(self, self._poll_job)
        _cancel_job(self, self._preview_job)
        _cancel_job(self, self._castem_job)
        self._poll_job = self._preview_job = self._castem_job = None
        _cancel_idle_draw(getattr(self, "preview_canvas", None))
        super().destroy()

    def confirm_close(self) -> bool:
        """False when the user prefers to let a running calculation finish.

        The host window calls this before it closes: the calculation runs in a
        background thread that ends with the application.
        """

        if not self.is_running():
            return True
        return bool(
            messagebox.askyesno(
                "LCL flow",
                "An LCL calculation is still running.\n\n"
                "Close anyway? The calculation stops and its results are not written.",
                parent=self,
            )
        )

    # ---- variables
    def _build_variables(self) -> None:
        defaults = form_defaults()
        if self.castem_version_provider is not None:
            try:
                version = str(self.castem_version_provider()).strip()
            except Exception:
                version = ""
            if version.isdigit():
                defaults["castem_version"] = version
        self.vars: dict[str, tk.Variable] = {}
        for key, value in defaults.items():
            if isinstance(value, bool):
                self.vars[key] = tk.BooleanVar(value=value)
            else:
                self.vars[key] = tk.StringVar(value=str(value))
        self.auto_open_var = tk.BooleanVar(value=True)
        self.status_var = tk.StringVar(value="Ready.")
        self.eta_note_var = tk.StringVar(value="")
        self.eta_status_var = tk.StringVar(value="")
        self.castem_status_var = tk.StringVar(value="")
        self.surface_status_var = tk.StringVar(
            value="Surface not checked yet: the preview uses a 0 to 500 um opening range."
        )
        for key, variable in self.vars.items():
            variable.trace_add("write", lambda *_args, name=key: self._on_change(name))

    def form(self) -> dict[str, Any]:
        return {key: variable.get() for key, variable in self.vars.items()}

    def settings(self) -> LCLSettings:
        """Validated settings of the panel; raises ``ValueError`` with a readable message."""

        return settings_from_form(self.form(), self._extra)

    def apply_settings(self, settings: LCLSettings) -> None:
        self._loading = True
        try:
            self._extra = hidden_options(settings)
            for key, value in form_from_settings(settings).items():
                self.vars[key].set(value)
        finally:
            self._loading = False
        self._refresh_states()
        self._schedule_preview()

    # ---- interface helpers
    def _label(self, parent, text: str, row: int, column: int) -> ttk.Label:
        label = ttk.Label(parent, text=text, style="Card.TLabel")
        label.grid(row=row, column=column, sticky="w", padx=(0, 7), pady=4)
        return label

    def _entry(
        self, parent, key: str, label: str, row: int, column: int, *, width: int = 14, tip: str = ""
    ) -> ttk.Entry:
        caption = self._label(parent, label, row, column)
        entry = ttk.Entry(
            parent, textvariable=self.vars[key], width=width, style="Scientific.TEntry"
        )
        entry.grid(row=row, column=column + 1, sticky="we", padx=(0, 12), pady=4)
        if tip:
            _Tooltip(caption, tip)
            _Tooltip(entry, tip)
        return entry

    def _combo(
        self,
        parent,
        key: str,
        label: str,
        values: tuple[str, ...],
        row: int,
        column: int,
        *,
        width: int = 14,
        tip: str = "",
    ) -> ttk.Combobox:
        caption = self._label(parent, label, row, column)
        combo = ttk.Combobox(
            parent,
            textvariable=self.vars[key],
            values=values,
            state="readonly",
            width=width,
            style="Scientific.TCombobox",
        )
        combo.grid(row=row, column=column + 1, sticky="we", padx=(0, 12), pady=4)
        if tip:
            _Tooltip(caption, tip)
            _Tooltip(combo, tip)
        return combo

    def _card(self, parent, title: str) -> ttk.LabelFrame:
        return ttk.LabelFrame(parent, text=title, style="Section.TLabelframe", padding=12)

    # ---- interface
    def _build_interface(self) -> None:
        self.columnconfigure(0, weight=3)
        self.columnconfigure(1, weight=3)
        self.columnconfigure(2, weight=4)
        self.rowconfigure(1, weight=1)

        intro = ttk.Label(
            self,
            text=(
                "Local cubic law on the crack plane: div(K grad P^2) = 0 for a gas, "
                "div(K grad P) = 0 for a liquid, solved with bilinear finite elements on the "
                "surface grid. The crack surface is the one selected in tab 1; holes and "
                "chambers of the 3D mesh are not part of this model."
            ),
            style="Muted.TLabel",
            wraplength=1250,
            justify="left",
        )
        intro.grid(row=0, column=0, columnspan=3, sticky="w", pady=(0, 8))

        self._build_model_card().grid(row=1, column=0, sticky="nsew", padx=(0, 9))
        middle = ttk.Frame(self, style="Scientific.TFrame")
        middle.grid(row=1, column=1, sticky="nsew", padx=(0, 9))
        middle.columnconfigure(0, weight=1)
        self._build_fluid_card(middle).grid(row=0, column=0, sticky="new")
        self._build_solver_card(middle).grid(row=1, column=0, sticky="new", pady=(9, 0))
        self._build_result_card().grid(row=1, column=2, sticky="nsew")
        self._build_actions().grid(row=2, column=0, columnspan=3, sticky="ew", pady=(10, 0))

    def _build_model_card(self) -> ttk.LabelFrame:
        card = self._card(self, "Permeability tensor K")
        card.columnconfigure(1, weight=1)
        card.columnconfigure(3, weight=1)
        self._combo(
            card,
            "plane",
            "Plane",
            SUPPORTED_PLANES,
            0,
            0,
            tip=(
                "inclined: the law is written on the local mid-surface of the crack, "
                "K = e^3 sqrt(det G) G^-1 with G = I + grad z grad z^T (anisotropic).\n"
                "projected: the law is written on the horizontal projected plane, K = e^3 I."
            ),
        )
        self._combo(
            card,
            "aperture",
            "Opening e",
            SUPPORTED_APERTURES,
            0,
            2,
            tip=(
                "normal: wall-normal gap e_n = e_z / sqrt(1 + |grad z|^2).\n"
                "vertical: e_z = zmax - zmin, measured along the opening axis."
            ),
        )
        ttk.Separator(card, orient="horizontal").grid(
            row=1, column=0, columnspan=4, sticky="ew", pady=8
        )
        self._combo(
            card,
            "eta_mode",
            "Factor eta",
            ETA_MODES,
            2,
            0,
            tip="Modification factor applied to K: constant, or a function of the local opening.",
        )
        ttk.Label(
            card, textvariable=self.eta_note_var, style="CardMuted.TLabel", wraplength=420,
            justify="left",
        ).grid(row=3, column=0, columnspan=4, sticky="w")

        holder = ttk.Frame(card, style="Card.TFrame")
        holder.grid(row=4, column=0, columnspan=4, sticky="ew", pady=(4, 0))
        holder.columnconfigure(0, weight=1)
        self.eta_frames: dict[str, ttk.Frame] = {}

        frame = ttk.Frame(holder, style="Card.TFrame")
        frame.columnconfigure(1, weight=1)
        self._entry(frame, "eta_constant", "eta (-)", 0, 0)
        self.eta_frames["constant"] = frame

        frame = ttk.Frame(holder, style="Card.TFrame")
        frame.columnconfigure(1, weight=1)
        frame.columnconfigure(3, weight=1)
        self._entry(frame, "eta_e0_um", "e0 (um)", 0, 0, width=10)
        self._entry(frame, "eta_exponent", "n (-)", 0, 2, width=10)
        self.eta_frames["power law"] = frame

        frame = ttk.Frame(holder, style="Card.TFrame")
        frame.columnconfigure(1, weight=1)
        variables = ", ".join(ETA_VARIABLES)
        self._entry(
            frame,
            "eta_expression",
            "eta(e) =",
            0,
            0,
            width=34,
            tip=(
                f"Variables: {variables}.\n"
                "Functions: min, max, clip, where, abs, sqrt, exp, log, log10, tanh, sin, cos, "
                "power, table. Powers are written **.\n"
                "Examples:  min(1, (e_um/150)**1.2)    where(e < 5e-5, 0.3, 1)    "
                "0.2 + 0.8*tanh(e/e_mean)"
            ),
        )
        self.eta_frames["expression"] = frame

        frame = ttk.Frame(holder, style="Card.TFrame")
        frame.columnconfigure(1, weight=1)
        self._label(frame, "Table file", 0, 0)
        ttk.Entry(frame, textvariable=self.vars["eta_table"], style="Scientific.TEntry").grid(
            row=0, column=1, sticky="we", pady=4
        )
        ttk.Button(
            frame, text="Browse", style="Quiet.TButton", command=self._browse_table
        ).grid(row=0, column=2, padx=(7, 0))
        self.eta_frames["table"] = frame

        for frame in self.eta_frames.values():
            frame.grid(row=0, column=0, sticky="ew")

        ttk.Checkbutton(
            card,
            text="Different factors along x and y (anisotropic)",
            variable=self.vars["anisotropic"],
            style="Card.TCheckbutton",
        ).grid(row=5, column=0, columnspan=4, sticky="w", pady=(8, 0))
        tip = (
            "Leave empty to use eta. With both given, K11 is scaled by eta_x, K22 by eta_y "
            "and K12 by sqrt(eta_x eta_y), which keeps K symmetric positive definite."
        )
        self.eta_x_entry = self._entry(card, "eta_x", "eta_x(e) =", 6, 0, tip=tip)
        self.eta_y_entry = self._entry(card, "eta_y", "eta_y(e) =", 6, 2, tip=tip)
        ttk.Label(
            card, textvariable=self.eta_status_var, style="CardMuted.TLabel", wraplength=420,
            justify="left", foreground=self.colors["danger"],
        ).grid(row=7, column=0, columnspan=4, sticky="w", pady=(4, 0))

        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        from matplotlib.figure import Figure

        self.preview_figure = Figure(figsize=(4.4, 3.1), dpi=90, facecolor="#ffffff")
        self.preview_canvas = FigureCanvasTkAgg(self.preview_figure, master=card)
        self.preview_canvas.get_tk_widget().grid(
            row=8, column=0, columnspan=4, sticky="nsew", pady=(6, 0)
        )
        card.rowconfigure(8, weight=1)
        ttk.Label(
            card, textvariable=self.surface_status_var, style="CardMuted.TLabel", wraplength=420,
            justify="left",
        ).grid(row=9, column=0, columnspan=4, sticky="w", pady=(4, 0))
        return card

    def _build_fluid_card(self, parent) -> ttk.LabelFrame:
        card = self._card(parent, "Fluid and boundary conditions")
        card.columnconfigure(1, weight=1)
        card.columnconfigure(3, weight=1)
        self._combo(card, "fluid", "Fluid", SUPPORTED_FLUIDS, 0, 0)
        self._combo(
            card,
            "flow_direction",
            "Flow along",
            SUPPORTED_FLOW_DIRECTIONS,
            0,
            2,
            width=8,
            tip="The inlet is the first edge met along this axis; the two other edges are walls.",
        )
        entry = self._entry(
            card,
            "inlet_pressure",
            "P inlet (Pa abs)",
            1,
            0,
            width=30,
            tip=(
                "One value, a list or a range, absolute pressures in Pa:\n"
                "  111325\n  111325, 151325, 201325\n  111325:201325:10000   (start:stop:step)"
            ),
        )
        entry.grid(columnspan=3)
        self._entry(card, "outlet_pressure", "P outlet (Pa abs)", 2, 0)
        self._entry(
            card,
            "temperature",
            "T wall (K)",
            2,
            2,
            tip="Wall temperature; also the gas temperature of the isothermal law.",
        )
        ttk.Checkbutton(
            card,
            text="Gas enters at another temperature",
            variable=self.vars["thermal"],
            style="Card.TCheckbutton",
        ).grid(row=3, column=0, columnspan=2, sticky="w", pady=(4, 0))
        self.inlet_temperature_entry = self._entry(
            card,
            "inlet_temperature",
            "T inlet (K)",
            3,
            2,
            tip=(
                "Adds the thermal entry model: the gas exchanges heat with the walls "
                "(Nusselt number of laminar flow between isothermal plates) and its "
                "viscosity and density follow the local temperature."
            ),
        )
        self._entry(card, "dynamic_viscosity", "Viscosity (Pa s)", 4, 0)
        self._combo(
            card,
            "viscosity_model",
            "mu(T)",
            SUPPORTED_VISCOSITY_MODELS,
            4,
            2,
            width=10,
            tip="constant, or Sutherland's law around the reference temperature.",
        )
        self.gas_constant_entry = self._entry(card, "gas_constant", "R gas (J/kg/K)", 5, 0)
        self.density_entry = self._entry(
            card,
            "density",
            "Density (kg/m3)",
            5,
            2,
            tip="Incompressible fluid only. Empty: ideal-gas density at the mean pressure.",
        )
        return card

    def _build_solver_card(self, parent) -> ttk.LabelFrame:
        card = self._card(parent, "Discretisation and solver")
        card.columnconfigure(1, weight=1)
        card.columnconfigure(3, weight=1)
        self._label(card, "Refinement", 0, 0)
        spin = ttk.Spinbox(
            card, from_=1, to=64, increment=1, textvariable=self.vars["refinement"], width=6
        )
        spin.grid(row=0, column=1, sticky="w", pady=4)
        _Tooltip(
            spin,
            "Each surface cell is split into refinement x refinement cells (bilinear walls). "
            "Use 'Grid convergence' to choose it.",
        )
        self._entry(
            card,
            "contact_threshold",
            "Contact below (m)",
            0,
            2,
            tip="Cells touching a node whose opening is below this value are closed.",
        )
        self._entry(
            card,
            "output_directory",
            "Output folder",
            1,
            0,
            tip="Relative to the working directory of the run, or an absolute path.",
        )
        checks = ttk.Frame(card, style="Card.TFrame")
        checks.grid(row=1, column=2, columnspan=2, sticky="w")
        ttk.Checkbutton(
            checks, text="CSV fields", variable=self.vars["write_csv"], style="Card.TCheckbutton"
        ).pack(side="left")
        ttk.Checkbutton(
            checks, text="PNG figures", variable=self.vars["write_figures"],
            style="Card.TCheckbutton",
        ).pack(side="left", padx=(8, 0))
        ttk.Separator(card, orient="horizontal").grid(
            row=2, column=0, columnspan=4, sticky="ew", pady=8
        )
        self._label(card, "Solver", 3, 0)
        choices = ttk.Frame(card, style="Card.TFrame")
        choices.grid(row=3, column=1, columnspan=3, sticky="w")
        ttk.Radiobutton(
            choices, text=BACKEND_LABELS["python"], value="python", variable=self.vars["backend"]
        ).pack(side="left")
        self.castem_radio = ttk.Radiobutton(
            choices, text=BACKEND_LABELS["castem"], value="castem", variable=self.vars["backend"]
        )
        self.castem_radio.pack(side="left", padx=(10, 0))
        self._entry(card, "castem_version", "Cast3M version", 4, 0, width=8)
        ttk.Label(
            card, textvariable=self.castem_status_var, style="CardMuted.TLabel", wraplength=300,
            justify="left",
        ).grid(row=4, column=2, columnspan=2, sticky="w")
        return card

    def _build_result_card(self) -> ttk.LabelFrame:
        card = self._card(self, "Results")
        card.columnconfigure(0, weight=1)
        card.rowconfigure(0, weight=1)
        self.summary_text = tk.Text(
            card,
            width=52,
            height=24,
            wrap="word",
            relief="flat",
            borderwidth=0,
            background=self.colors["card"],
            foreground=self.colors["ink"],
            font=("Consolas", 9),
        )
        self.summary_text.grid(row=0, column=0, sticky="nsew")
        scroll = ttk.Scrollbar(card, orient="vertical", command=self.summary_text.yview)
        scroll.grid(row=0, column=1, sticky="ns")
        self.summary_text.configure(yscrollcommand=scroll.set)
        self._set_summary(
            "No LCL result yet.\n\nRun the simulation, then open 'Post-process results' for "
            "the pressure, temperature and velocity fields."
        )
        return card

    def _build_actions(self) -> ttk.Frame:
        bar = ttk.Frame(self, style="Scientific.TFrame")
        self.run_button = ttk.Button(
            bar, text="Run LCL simulation", style="Primary.TButton", command=self.run
        )
        self.run_button.pack(side="left")
        self.post_button = ttk.Button(
            bar, text="Post-process results", style="Accent.TButton", command=self.postprocess
        )
        self.post_button.pack(side="left", padx=(8, 0))
        self.check_button = ttk.Button(
            bar, text="Check surface", style="Quiet.TButton", command=self.check_surface
        )
        self.check_button.pack(side="left", padx=(8, 0))
        self.convergence_button = ttk.Button(
            bar, text="Grid convergence", style="Quiet.TButton", command=self.convergence
        )
        self.convergence_button.pack(side="left", padx=(8, 0))
        ttk.Button(
            bar, text="Save settings", style="Quiet.TButton", command=self._save_settings
        ).pack(side="left", padx=(8, 0))
        ttk.Button(
            bar, text="Load settings", style="Quiet.TButton", command=self._load_settings
        ).pack(side="left", padx=(8, 0))
        ttk.Checkbutton(
            bar, text="Open the results when the run ends", variable=self.auto_open_var
        ).pack(side="left", padx=(14, 0))
        self.progress = ttk.Progressbar(
            bar, mode="indeterminate", length=120, style="Scientific.Horizontal.TProgressbar"
        )
        self.progress.pack(side="right")
        ttk.Label(bar, textvariable=self.status_var, style="Muted.TLabel").pack(
            side="right", padx=(0, 10)
        )
        return bar

    # ---- state
    def _on_change(self, name: str) -> None:
        if self._loading:
            return
        if name in ("eta_mode", "anisotropic", "thermal", "fluid", "castem_version"):
            self._refresh_states()
        if name.startswith("eta") or name in ("anisotropic", "aperture"):
            self._schedule_preview()

    def _refresh_states(self) -> None:
        mode = str(self.vars["eta_mode"].get())
        for name, frame in self.eta_frames.items():
            if name == mode:
                frame.grid()
            else:
                frame.grid_remove()
        self.eta_note_var.set(ETA_MODE_NOTES.get(mode, ""))
        anisotropic = "normal" if self.vars["anisotropic"].get() else "disabled"
        self.eta_x_entry.configure(state=anisotropic)
        self.eta_y_entry.configure(state=anisotropic)
        self.inlet_temperature_entry.configure(
            state="normal" if self.vars["thermal"].get() else "disabled"
        )
        gas = str(self.vars["fluid"].get()) == "ideal_gas"
        self.density_entry.configure(state="disabled" if gas else "normal")
        self._refresh_castem_status(str(self.vars["castem_version"].get()).strip())

    def _refresh_castem_status(self, version: str) -> None:
        if not version.isdigit():
            self._show_castem_status(version, None)
            return
        if version in self._castem_found:
            self._show_castem_status(version, self._castem_found[version])
            return
        self.castem_radio.configure(state="disabled")
        self.castem_status_var.set(f"Looking for Cast3M {version}...")
        if version in self._castem_lookups:
            return
        result: list[Path | None] = []

        def lookup() -> None:
            try:
                result.append(find_castem(version))
            except Exception:  # noqa: BLE001 - shown as "not found"
                result.append(None)

        thread = threading.Thread(target=lookup, name=f"cast3m-{version}", daemon=True)
        self._castem_lookups[version] = (thread, result)
        thread.start()
        if self._castem_job is None:
            self._castem_job = self.after(200, self._collect_castem_lookups)

    def _collect_castem_lookups(self) -> None:
        self._castem_job = None
        pending = False
        for version, (thread, result) in list(self._castem_lookups.items()):
            if thread.is_alive():
                pending = True
                continue
            del self._castem_lookups[version]
            self._castem_found[version] = result[0] if result else None
        try:
            current = str(self.vars["castem_version"].get()).strip()
            if current in self._castem_found:
                self._show_castem_status(current, self._castem_found[current])
            if pending:
                self._castem_job = self.after(200, self._collect_castem_lookups)
        except tk.TclError:  # the panel was closed meanwhile
            pass

    def _show_castem_status(self, version: str, executable: Path | None) -> None:
        if executable is None:
            self.castem_radio.configure(state="disabled")
            self.castem_status_var.set(
                f"Cast3M {version or '?'} not found on this machine (set CASTEM_PATH to its "
                "launcher to enable it)."
            )
            if str(self.vars["backend"].get()) == "castem":
                self.vars["backend"].set("python")
        else:
            self.castem_radio.configure(state="normal")
            if executable.name.lower().endswith("-wsl.cmd"):
                from dem_crack_mesher.runtime.platform_runtime import describe_castem_launcher

                details = describe_castem_launcher(executable)
                self.castem_status_var.set(
                    f"Found in WSL ({details.get('distribution', '?')}): "
                    f"{details.get('linux_launcher', executable)}"
                )
            else:
                self.castem_status_var.set(f"Found: {executable}")

    def _set_summary(self, text: str) -> None:
        self.summary_text.configure(state="normal")
        self.summary_text.delete("1.0", "end")
        self.summary_text.insert("1.0", text)
        self.summary_text.configure(state="disabled")

    def _log(self, message: str) -> None:
        if self.host_log is not None:
            try:
                self.host_log(message)
            except Exception:
                pass

    def _browse_table(self) -> None:
        path = filedialog.askopenfilename(
            parent=self,
            title="eta table (opening in m, eta)",
            filetypes=[("Tables", "*.csv *.txt *.dat"), ("All files", "*")],
        )
        if path:
            self.vars["eta_table"].set(path)

    # ---- eta preview
    def _schedule_preview(self, *_args) -> None:
        _cancel_job(self, self._preview_job)
        self._preview_job = self.after(350, self._refresh_preview)

    def _refresh_preview(self) -> None:
        self._preview_job = None
        form = self.form()
        try:
            eta = compose_eta(form)
            anisotropic = bool(form["anisotropic"])
            preview = LCLSettings(
                eta=eta,
                eta_x=str(form["eta_x"]).strip() if anisotropic else "",
                eta_y=str(form["eta_y"]).strip() if anisotropic else "",
                eta_table=str(form["eta_table"]).strip(),
            )
            table = load_eta_table(preview, self._base_directory())
            openings = self._openings.get(str(form["aperture"]))
            post.draw_eta(self.preview_figure, preview, openings=openings, table=table)
        except Exception as exc:
            self.eta_status_var.set(str(exc))
            return
        self.eta_status_var.set("")
        self.preview_canvas.draw_idle()

    def _base_directory(self) -> Path | None:
        try:
            return Path(self.workdir_provider())
        except Exception:
            return None

    def _remember_geometry(self, geometry: LCLGeometry) -> None:
        open_cells = geometry.open_cells
        self._openings = {
            "normal": geometry.e_n[open_cells],
            "vertical": geometry.e_z[open_cells],
        }
        ny, nx = geometry.shape
        total = open_cells.size
        closed = int(total - open_cells.sum())
        mean_gap = float(geometry.e_n[open_cells].mean()) * 1e6 if open_cells.any() else 0.0
        self.surface_status_var.set(
            f"Surface: {nx} x {ny} cells, {closed} closed "
            f"({100.0 * closed / total:.3g} %), mean wall-normal gap {mean_gap:.4g} um."
        )
        self._schedule_preview()

    # ---- worker
    def is_running(self) -> bool:
        return self.worker is not None and self.worker.is_alive()

    def _set_running(self, running: bool, message: str = "") -> None:
        state = "disabled" if running else "normal"
        for button in (self.run_button, self.check_button, self.convergence_button):
            button.configure(state=state)
        if running:
            self.progress.start(12)
        else:
            self.progress.stop()
        if message:
            self.status_var.set(message)

    def _start(self, task: str, message: str) -> None:
        if self.is_running():
            return
        try:
            settings = self.settings()
            workdir = Path(self.workdir_provider())
            source = self.surface_source()
            if settings.backend == "castem":
                version = str(settings.castem_version)
                if version in self._castem_lookups:
                    raise RuntimeError(
                        f"Still looking for Cast3M {version}; try again in a moment."
                    )
                found = (
                    self._castem_found[version]
                    if version in self._castem_found
                    else find_castem(version)
                )
                if found is None:
                    raise FileNotFoundError(
                        f"Cast3M {version} was not found; choose the built-in solver."
                    )
        except Exception as exc:
            messagebox.showerror("LCL settings", str(exc), parent=self)
            return
        self._set_running(True, message)

        def worker() -> None:
            try:
                from dem_crack_mesher.surface.surface_generation import build_surface_grid

                grid = build_surface_grid(source)
                if task == "check":
                    payload: Any = build_geometry(
                        grid.x,
                        grid.y,
                        grid.zmin,
                        grid.zmax,
                        refinement=settings.refinement,
                        contact_threshold=settings.contact_threshold,
                    )
                elif task == "convergence":
                    payload = grid_convergence(
                        grid.x, grid.y, grid.zmin, grid.zmax, settings, base_directory=workdir
                    )
                else:
                    result = run_lcl(
                        grid,
                        settings,
                        workdir,
                        base_directory=workdir,
                        log=lambda text: self.messages.put(("log", text)),
                    )
                    payload = (result, result_directory(settings, workdir))
                self.messages.put((task, payload))
            except Exception as exc:
                self.messages.put(("error", exc))

        self.worker = threading.Thread(target=worker, name=f"lcl-{task}", daemon=True)
        self.worker.start()

    def run(self) -> None:
        self._start("run", "Solving the local cubic law...")

    def check_surface(self) -> None:
        self._start("check", "Reading the crack surface...")

    def convergence(self) -> None:
        self._start("convergence", "Grid convergence: refinement 1, 2 and 4...")

    def _poll_worker(self) -> None:
        _cancel_job(self, self._poll_job)  # a direct call must not leave a second timer behind
        self._poll_job = None
        try:
            while True:
                kind, payload = self.messages.get_nowait()
                if kind == "log":
                    self._log(payload)
                elif kind == "run":
                    self._run_finished(*payload)
                elif kind == "check":
                    self._set_running(False, "Surface checked.")
                    self._remember_geometry(payload)
                elif kind == "convergence":
                    self._convergence_finished(payload)
                else:
                    self._failed(payload)
        except queue.Empty:
            pass
        finally:
            # keep polling even if a handler failed, and stop with the widget
            try:
                alive = bool(self.winfo_exists())
            except Exception:
                alive = False
            self._poll_job = self.after(100, self._poll_worker) if alive else None

    def _run_finished(self, result: LCLResult, directory: Path) -> None:
        self.last_result = result
        self.last_directory = directory
        self._remember_geometry(result.geometry)
        self._set_summary(post.format_summary(result) + f"\nFiles: {directory}\n")
        last = result.cases[-1].summary
        self._set_running(
            False,
            f"Done: {float(last['mass_flow_kg_s']):.4e} kg/s at "
            f"P_in = {float(last['inlet_pressure_Pa']):.6g} Pa.",
        )
        if self.auto_open_var.get():
            self._show_results(result, directory)

    def _convergence_finished(self, report: Mapping[str, Any]) -> None:
        lines = ["GRID CONVERGENCE", "  refinement      cells   conductance (m3)     change"]
        for level in report["levels"]:
            change = level.get("change_from_previous")
            lines.append(
                f"  {level['refinement']:>10d} {level['cells']:>10d}   "
                f"{level['conductance_m3']:.8e}   "
                + ("" if change is None else f"{100.0 * change:+.3f} %")
            )
        if report.get("apparent_order") is not None:
            lines += [
                f"  apparent order           {float(report['apparent_order']):.3g}",
                f"  extrapolated conductance {float(report['extrapolated_conductance_m3']):.8e} m3",
                "  finest grid is within    "
                f"{100.0 * abs(float(report['estimated_error_of_finest'])):.3g} % of it",
            ]
        self._set_summary("\n".join(lines) + "\n")
        self._log("".join(f"[LCL] {line}\n" for line in lines))
        self._set_running(False, "Grid convergence done.")

    def _failed(self, error: Exception) -> None:
        self._set_running(False, "Failed.")
        self._log(f"[LCL] Error: {error}\n")
        messagebox.showerror("LCL flow", str(error), parent=self)

    # ---- post-processing
    def postprocess(self) -> None:
        """Open the post-processing window on the last result, or on a result picked on disk."""

        if self.last_result is not None:
            self._show_results(self.last_result, self.last_directory)
            return
        if self.is_running():
            # the run is about to replace the files of the result folder
            self.status_var.set("The calculation is running; its results open when it finishes.")
            return
        candidate: Path | None = None
        try:
            candidate = result_directory(self.settings(), Path(self.workdir_provider())) / RESULT_FILE
        except Exception:
            candidate = None
        if candidate is None or not candidate.is_file():
            picked = filedialog.askopenfilename(
                parent=self,
                title="LCL result file",
                filetypes=[("LCL results", RESULT_FILE), ("HDF5", "*.h5"), ("All files", "*")],
            )
            if not picked:
                return
            candidate = Path(picked)
        try:
            result = load_results(candidate)
        except Exception as exc:
            messagebox.showerror("LCL results", str(exc), parent=self)
            return
        self.last_result = result
        self.last_directory = candidate.parent
        self._remember_geometry(result.geometry)
        self._set_summary(post.format_summary(result) + f"\nFiles: {candidate.parent}\n")
        self._show_results(result, candidate.parent)

    def _show_results(self, result: LCLResult, directory: Path | None) -> None:
        window = self.post_window
        if window is not None and window.winfo_exists():
            window.set_result(result, directory)
            window.lift()
            return
        self.post_window = LCLPostWindow(self, result, directory=directory)

    # ---- settings files
    def _save_settings(self) -> None:
        try:
            settings = self.settings()
        except Exception as exc:
            messagebox.showerror("LCL settings", str(exc), parent=self)
            return
        path = filedialog.asksaveasfilename(
            parent=self,
            title="Save LCL settings",
            defaultextension=".ini",
            initialfile="lcl.ini",
            filetypes=[("INI", "*.ini"), ("All files", "*")],
        )
        if not path:
            return
        try:
            write_settings_file(Path(path), settings)
        except OSError as exc:
            messagebox.showerror("LCL settings", str(exc), parent=self)
            return
        self.status_var.set(f"Settings saved to {Path(path).name}.")

    def _load_settings(self) -> None:
        path = filedialog.askopenfilename(
            parent=self,
            title="Load LCL settings ([lcl] section)",
            filetypes=[("INI", "*.ini"), ("All files", "*")],
        )
        if not path:
            return
        try:
            settings = read_settings_file(Path(path))
        except Exception as exc:
            messagebox.showerror("LCL settings", str(exc), parent=self)
            return
        self.apply_settings(settings)
        self.status_var.set(f"Settings loaded from {Path(path).name}.")


# --------------------------------------------------------------------------- results window
class LCLPostWindow(tk.Toplevel):
    """Pressure, temperature, velocity and model fields of an LCL result."""

    def __init__(
        self, parent: tk.Misc, result: LCLResult, *, directory: Path | None = None
    ) -> None:
        super().__init__(parent)
        self.colors = _colors(parent)
        self.title("LCL post-processing")
        self.geometry("1280x800")
        self.minsize(900, 600)
        self.configure(background=self.colors["surface"])
        self.result = result
        self.directory = directory
        self._field_keys: dict[str, str] = {}
        self._redraw_job: str | None = None
        self._dialog_open = False
        self._pending_result: tuple[LCLResult, Path | None] | None = None
        self.case_var = tk.StringVar()
        self.plot_var = tk.StringVar(value=PLOT_KINDS[0])
        self.field_var = tk.StringVar()
        self.cmap_var = tk.StringVar(value="default")
        self.stream_var = tk.BooleanVar(value=True)
        self.log_var = tk.BooleanVar(value=False)
        self.status_var = tk.StringVar(value="")
        self._build()
        self.set_result(result, directory)

    def _build(self) -> None:
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
        from matplotlib.figure import Figure

        controls = ttk.Frame(self, style="Scientific.TFrame", padding=(12, 10, 12, 4))
        controls.pack(side="top", fill="x")
        # two rows, so that every control stays visible at the minimum window width
        first = ttk.Frame(controls, style="Scientific.TFrame")
        first.pack(side="top", fill="x")
        second = ttk.Frame(controls, style="Scientific.TFrame")
        second.pack(side="top", fill="x", pady=(6, 0))

        def labelled(
            row: ttk.Frame, text: str, variable: tk.StringVar, values, width: int
        ) -> ttk.Combobox:
            ttk.Label(row, text=text, style="Scientific.TLabel").pack(side="left")
            combo = ttk.Combobox(
                row,
                textvariable=variable,
                values=values,
                state="readonly",
                width=width,
                style="Scientific.TCombobox",
            )
            combo.pack(side="left", padx=(5, 12))
            combo.bind("<<ComboboxSelected>>", self._schedule_redraw)
            return combo

        self.plot_combo = labelled(first, "Plot", self.plot_var, PLOT_KINDS, 26)
        self.field_combo = labelled(first, "Field", self.field_var, (), 30)
        self.case_combo = labelled(first, "Load", self.case_var, (), 24)
        self.cmap_combo = labelled(
            second, "Colours", self.cmap_var, ("default", *post.COLORMAPS), 9
        )
        self.stream_check = ttk.Checkbutton(
            second, text="Streamlines", variable=self.stream_var, command=self._schedule_redraw
        )
        self.stream_check.pack(side="left")
        self.log_check = ttk.Checkbutton(
            second, text="Log scale", variable=self.log_var, command=self._schedule_redraw
        )
        self.log_check.pack(side="left", padx=(8, 0))

        footer = ttk.Frame(self, style="Scientific.TFrame", padding=(12, 4, 12, 10))
        footer.pack(side="bottom", fill="x")
        ttk.Button(
            footer, text="Save figure", style="Quiet.TButton", command=self._save_figure
        ).pack(side="left")
        ttk.Button(
            footer, text="Export field (CSV)", style="Quiet.TButton", command=self._export_field
        ).pack(side="left", padx=(8, 0))
        self.folder_button = ttk.Button(
            footer, text="Open result folder", style="Quiet.TButton", command=self._open_folder
        )
        self.folder_button.pack(side="left", padx=(8, 0))
        ttk.Button(
            footer, text="Open other results", style="Quiet.TButton", command=self._open_other
        ).pack(side="left", padx=(8, 0))
        ttk.Label(footer, textvariable=self.status_var, style="Muted.TLabel").pack(
            side="right"
        )

        body = ttk.Frame(self, style="Scientific.TFrame", padding=(12, 0, 12, 0))
        body.pack(side="top", fill="both", expand=True)
        side = ttk.Frame(body, style="Scientific.TFrame")
        side.pack(side="right", fill="y", padx=(10, 0))
        self.summary_text = tk.Text(
            side,
            width=46,
            wrap="word",
            relief="flat",
            borderwidth=0,
            background=self.colors["card"],
            foreground=self.colors["ink"],
            font=("Consolas", 9),
        )
        self.summary_text.pack(side="left", fill="y")
        scroll = ttk.Scrollbar(side, orient="vertical", command=self.summary_text.yview)
        scroll.pack(side="left", fill="y")
        self.summary_text.configure(yscrollcommand=scroll.set)

        plot = ttk.Frame(body, style="Scientific.TFrame")
        plot.pack(side="left", fill="both", expand=True)
        self.figure = Figure(figsize=(8.6, 6.2), dpi=100, facecolor="#ffffff")
        self.canvas = FigureCanvasTkAgg(self.figure, master=plot)
        self.toolbar = NavigationToolbar2Tk(self.canvas, plot, pack_toolbar=False)
        self.toolbar.update()
        self.toolbar.pack(side="bottom", fill="x")
        self.canvas.get_tk_widget().pack(side="top", fill="both", expand=True)
        self.canvas.mpl_connect("motion_notify_event", self._on_motion)

    # ---- content
    def destroy(self) -> None:
        """Cancel the pending redraws before the widgets go away."""

        _cancel_job(self, self._redraw_job)
        self._redraw_job = None
        self._pending_result = None
        _cancel_idle_draw(getattr(self, "canvas", None))
        super().destroy()

    @contextmanager
    def _frozen(self) -> Iterator[None]:
        """Keep the displayed result while a save dialog and its action run.

        A calculation can finish while the dialog is open; its result is shown
        once the file has been written, so the file holds what was on screen.
        """

        self._dialog_open = True
        try:
            yield
        finally:
            self._dialog_open = False
            pending, self._pending_result = self._pending_result, None
            if pending is not None and self.winfo_exists():
                self.set_result(*pending)

    def set_result(self, result: LCLResult, directory: Path | None) -> None:
        if self._dialog_open:
            self._pending_result = (result, directory)
            return
        self.result = result
        self.directory = directory
        self.title(
            "LCL post-processing" + (f"  -  {directory}" if directory is not None else "")
        )
        keys = post.available_fields(result)
        self._field_keys = {post.FIELDS[key].label: key for key in keys}
        labels = list(self._field_keys)
        self.field_combo.configure(values=labels)
        if self.field_var.get() not in self._field_keys:
            self.field_var.set(labels[0])
        cases = [
            f"{index + 1}:  P_in = {case.inlet_pressure:.6g} Pa"
            for index, case in enumerate(result.cases)
        ]
        self.case_combo.configure(values=cases)
        self.case_var.set(cases[-1])
        self.folder_button.configure(state="normal" if directory is not None else "disabled")
        self._redraw()

    def _case_index(self) -> int:
        index = self.case_combo.current()
        return index if 0 <= index < len(self.result.cases) else len(self.result.cases) - 1

    def _field_key(self) -> str:
        return self._field_keys.get(self.field_var.get(), "pressure")

    def _schedule_redraw(self, *_args) -> None:
        _cancel_job(self, self._redraw_job)
        self._redraw_job = self.after(60, self._redraw)

    def _release_toolbar_tool(self) -> None:
        """Switch Pan/Zoom off: the axes built by a redraw do not know the active tool.

        Left on, a drag on a new 3D view would pan and rotate at the same time.
        """

        mode = str(getattr(self.toolbar, "mode", ""))
        try:
            if mode == "pan/zoom":
                self.toolbar.pan()
            elif mode == "zoom rect":
                self.toolbar.zoom()
        except Exception:
            pass

    def _redraw(self) -> None:
        _cancel_job(self, self._redraw_job)
        self._redraw_job = None
        self._release_toolbar_tool()
        kind = self.plot_var.get()
        index = self._case_index()
        key = self._field_key()
        field_plot = kind in PLOT_KINDS[:2]
        self.field_combo.configure(state="readonly" if field_plot else "disabled")
        self.cmap_combo.configure(state="readonly" if field_plot else "disabled")
        self.log_check.configure(state="normal" if field_plot else "disabled")
        self.stream_check.configure(state="normal" if kind == PLOT_KINDS[0] else "disabled")
        self.case_combo.configure(
            state="disabled" if kind in (PLOT_KINDS[3], PLOT_KINDS[5]) else "readonly"
        )
        cmap = None if self.cmap_var.get() == "default" else self.cmap_var.get()
        try:
            if kind == PLOT_KINDS[0]:
                post.draw_field(
                    self.figure,
                    self.result,
                    key,
                    index,
                    view="map",
                    streamlines=bool(self.stream_var.get()),
                    cmap=cmap,
                    log_scale=bool(self.log_var.get()),
                )
            elif kind == PLOT_KINDS[1]:
                post.draw_field(
                    self.figure,
                    self.result,
                    key,
                    index,
                    view="surface",
                    cmap=cmap,
                    log_scale=bool(self.log_var.get()),
                )
            elif kind == PLOT_KINDS[2]:
                post.draw_profiles(self.figure, self.result, index)
            elif kind == PLOT_KINDS[3]:
                post.draw_flow_curve(self.figure, self.result, index)
            elif kind == PLOT_KINDS[4]:
                post.draw_overview(self.figure, self.result, index)
            else:
                opening = self.result.permeability.opening[self.result.geometry.open_cells]
                post.draw_eta(
                    self.figure, self.result.settings, openings=opening, table=self.result.eta_table
                )
        except Exception as exc:
            self.status_var.set(f"Cannot draw: {exc}")
        else:
            self.status_var.set("")
        self.canvas.draw_idle()
        self.summary_text.configure(state="normal")
        self.summary_text.delete("1.0", "end")
        self.summary_text.insert("1.0", post.format_summary(self.result, index))
        self.summary_text.configure(state="disabled")

    def _on_motion(self, event) -> None:
        if self.plot_var.get() != PLOT_KINDS[0] or event.inaxes is None:
            return
        axes = self.figure.axes
        if not axes or event.inaxes is not axes[0] or event.xdata is None or event.ydata is None:
            return
        scale, unit = post.length_unit(self.result)
        key = self._field_key()
        found = post.probe(
            self.result, key, self._case_index(), event.xdata / scale, event.ydata / scale
        )
        where = f"x = {event.xdata:.5g} {unit},  y = {event.ydata:.5g} {unit}"
        if found is None:
            self.status_var.set(f"{where}:  closed")
        else:
            self.status_var.set(
                f"{where}:  {post.FIELDS[key].label} = {found[0]:.6g} {found[1]}"
            )

    # ---- actions
    def _save_figure(self) -> None:
        with self._frozen():
            path = filedialog.asksaveasfilename(
                parent=self,
                title="Save figure",
                defaultextension=".png",
                initialdir=str(self.directory) if self.directory is not None else None,
                initialfile=f"lcl_{self._field_key()}.png",
                filetypes=[("PNG", "*.png"), ("PDF", "*.pdf"), ("SVG", "*.svg")],
            )
            if not path:
                return
            try:
                self.figure.savefig(path, dpi=200, facecolor="#ffffff")
            except Exception as exc:
                messagebox.showerror("Save figure", str(exc), parent=self)
                return
            self.status_var.set(f"Figure saved to {path}")

    def _export_field(self) -> None:
        with self._frozen():
            result = self.result
            key = self._field_key()
            index = self._case_index()
            path = filedialog.asksaveasfilename(
                parent=self,
                title="Export field",
                defaultextension=".csv",
                initialdir=str(self.directory) if self.directory is not None else None,
                initialfile=f"lcl_{key}_load{index + 1}.csv",
                filetypes=[("CSV", "*.csv")],
            )
            if not path:
                return
            try:
                values, location = post.field_values(result, key, index)
                spec = post.FIELDS[key]
                unit = "SI units" if spec.scale != 1.0 else spec.unit
                header = (
                    f"{spec.label} ({unit}), {location} values, rows = y, columns = x; "
                    f"P_in = {result.cases[index].inlet_pressure:.10g} Pa"
                )
                np.savetxt(path, np.asarray(values, dtype=float), delimiter=",", header=header)
            except Exception as exc:
                messagebox.showerror("Export field", str(exc), parent=self)
                return
            self.status_var.set(f"Field exported to {path}")

    def _open_folder(self) -> None:
        if self.directory is None:
            return
        try:
            open_path(self.directory)
        except Exception as exc:
            messagebox.showerror("Open result folder", str(exc), parent=self)

    def _open_other(self) -> None:
        picked = filedialog.askopenfilename(
            parent=self,
            title="LCL result file",
            initialdir=str(self.directory) if self.directory is not None else None,
            filetypes=[("LCL results", RESULT_FILE), ("HDF5", "*.h5"), ("All files", "*")],
        )
        if not picked:
            return
        try:
            result = load_results(Path(picked))
        except Exception as exc:
            messagebox.showerror("LCL results", str(exc), parent=self)
            return
        self.set_result(result, Path(picked).parent)


def main(argv: list[str] | None = None) -> int:
    """Open the post-processing window on a result folder: ``python dem_crack_mesher.py lcl-results <folder>``."""

    import sys

    arguments = sys.argv[1:] if argv is None else argv
    root = tk.Tk()
    root.withdraw()
    path = arguments[0] if arguments else filedialog.askopenfilename(
        title="LCL result file",
        filetypes=[("LCL results", RESULT_FILE), ("HDF5", "*.h5"), ("All files", "*")],
    )
    if not path:
        root.destroy()
        return 1
    try:
        result = load_results(Path(path))
        directory = Path(path) if Path(path).is_dir() else Path(path).parent
        window = LCLPostWindow(root, result, directory=directory)
    except Exception as exc:
        messagebox.showerror("LCL results", str(exc), parent=root)
        root.destroy()
        return 1
    window.protocol("WM_DELETE_WINDOW", root.destroy)
    root.mainloop()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
