"""LCL tab: form logic, and the Tk code exercised against a strict stand-in for Tk.

No display is needed.  The stand-in accepts only the widget options, methods and
geometry-manager rules that real Tk accepts for the widgets the panel uses, so a
misspelt option or attribute, or ``pack`` mixed with ``grid`` in one container,
fails here as it would on screen.  One test runs with real Tk when a display exists.
"""

import importlib
import sys
import types
from pathlib import Path

import numpy as np
import pytest

from dem_crack_mesher.app import lcl_gui as gui
from dem_crack_mesher.flow.lcl_flow import LCLSettings

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "examples" / "input"
STEM = "ti60_crpa1_smfa5_numsp50_opmin1"


# ----------------------------------------------------------------- form logic
def test_default_form_gives_default_settings():
    form = gui.form_defaults()
    assert form["eta_mode"] == "constant" and form["thermal"] is False
    assert gui.settings_from_form(form, gui.hidden_options(LCLSettings())) == LCLSettings()
    assert gui.settings_from_form(form) == LCLSettings()


@pytest.mark.parametrize(
    "settings",
    [
        LCLSettings(eta="0.35"),
        LCLSettings(eta="min(1, (e_um/170)**1.13)"),
        LCLSettings(eta="where(e < 5e-5, 0.3, 1)", eta_x="0.5", eta_y="e/e_mean"),
        LCLSettings(eta="table(e)", eta_table="/data/eta.csv"),
        LCLSettings(eta="0.5*table(e)", eta_table="eta.csv"),
        LCLSettings(inlet_temperature=350.0, viscosity_model="sutherland", nusselt_number=8.0),
        LCLSettings(fluid="incompressible", density=998.2, dynamic_viscosity=1e-3,
                    inlet_pressure="102325, 103325"),
        LCLSettings(plane="projected", aperture="vertical", flow_direction="-x", refinement=4,
                    backend="castem", castem_version="26", write_csv=False, figure_dpi=90,
                    castem_timeout=120.0, output_directory="out/lcl"),
    ],
)
def test_settings_survive_the_form(settings):
    settings = settings.validated()
    form = gui.form_from_settings(settings)
    assert gui.settings_from_form(form, gui.hidden_options(settings)) == settings


def test_eta_modes():
    form = gui.form_defaults()
    assert gui.form_from_settings(LCLSettings(eta="min(1, (e_um/170)**1.13)"))["eta_mode"] == "power law"
    assert gui.form_from_settings(LCLSettings(eta="table(e)"))["eta_mode"] == "table"
    assert gui.form_from_settings(LCLSettings(eta="e/e_mean"))["eta_mode"] == "expression"
    form.update({"eta_mode": "power law", "eta_e0_um": "150", "eta_exponent": "1.2"})
    assert gui.compose_eta(form) == "min(1, (e_um/150)**1.2)"
    assert gui.settings_from_form(form).eta == "min(1, (e_um/150)**1.2)"
    for bad in ({"eta_e0_um": "0"}, {"eta_e0_um": "wide"}, {"eta_exponent": "-1"}, {"eta_exponent": ""}):
        with pytest.raises(ValueError):
            gui.compose_eta({**form, **bad})
    form.update({"eta_mode": "constant", "eta_constant": "e/2"})
    with pytest.raises(ValueError, match="expression mode"):
        gui.compose_eta(form)
    form.update({"eta_mode": "table", "eta_table": ""})
    with pytest.raises(ValueError, match="table file"):
        gui.settings_from_form(form)
    form.update({"eta_mode": "expression", "eta_expression": "0.5", "eta_table": "left-over.csv"})
    assert gui.settings_from_form(form).eta_table == ""
    form.update({"anisotropic": False, "eta_x": "0.1", "eta_y": "0.2"})
    assert gui.settings_from_form(form).eta_x == ""
    form["anisotropic"] = True
    assert gui.settings_from_form(form).eta_y == "0.2"
    with pytest.raises(ValueError):
        gui.compose_eta({**form, "eta_mode": "spline"})


def test_form_errors_name_the_field():
    form = gui.form_defaults()
    with pytest.raises(ValueError, match="Inlet pressure is empty"):
        gui.settings_from_form({**form, "inlet_pressure": " "})
    with pytest.raises(ValueError, match="temperature = 'warm' is not a number"):
        gui.settings_from_form({**form, "temperature": "warm"})
    with pytest.raises(ValueError, match="refinement"):
        gui.settings_from_form({**form, "refinement": "2.5"})
    with pytest.raises(ValueError, match="Inlet temperature is empty"):
        gui.settings_from_form({**form, "thermal": True, "inlet_temperature": ""})
    thermal = gui.settings_from_form({**form, "thermal": True, "inlet_temperature": "350"})
    assert thermal.inlet_temperature == 350.0 and thermal.thermal
    assert gui.settings_from_form({**form, "density": ""}).density is None


def test_settings_files(tmp_path):
    settings = LCLSettings(
        eta="min(1, (e_um/150)**1.2) % 2", inlet_pressure="111325:201325:30000", refinement=2
    ).validated()
    path = tmp_path / "lcl.ini"
    gui.write_settings_file(path, settings)
    assert gui.read_settings_file(path) == settings
    (tmp_path / "eta.csv").write_text("0, 0.1\n1e-4, 1\n", encoding="utf-8")
    path.write_text("[lcl]\neta = table(e)\neta_table = eta.csv\n", encoding="utf-8")
    assert gui.read_settings_file(path).eta_table == str(tmp_path / "eta.csv")
    assert gui.read_settings_file(ROOT / "examples" / "lcl" / "run.ini").refinement == 2
    path.write_text("[run]\noperation = mesh\n", encoding="utf-8")
    with pytest.raises(ValueError, match=r"no \[lcl\] section"):
        gui.read_settings_file(path)
    assert gui.result_directory(LCLSettings(), tmp_path) == tmp_path / "lcl_results"
    absolute = LCLSettings(output_directory=str(tmp_path / "elsewhere"))
    assert gui.result_directory(absolute, Path("/ignored")) == tmp_path / "elsewhere"


# ----------------------------------------------------------------- strict stand-in for Tk
GRID_OPTIONS = {"row", "column", "sticky", "padx", "pady", "columnspan", "rowspan", "ipadx", "ipady"}
PACK_OPTIONS = {"side", "fill", "expand", "padx", "pady", "anchor", "ipadx", "ipady"}
WIDGET_OPTIONS = {
    "Frame": {"style", "padding", "width", "height"},
    "LabelFrame": {"text", "style", "padding"},
    "Label": {"text", "textvariable", "style", "wraplength", "justify", "foreground", "padding",
              "width", "anchor"},
    "Entry": {"textvariable", "width", "style", "state", "justify"},
    "Combobox": {"textvariable", "values", "state", "width", "style"},
    "Checkbutton": {"text", "variable", "command", "style", "state"},
    "Radiobutton": {"text", "value", "variable", "command", "style", "state"},
    "Button": {"text", "command", "style", "state", "width"},
    "Spinbox": {"from_", "to", "increment", "textvariable", "width", "state", "style"},
    "Progressbar": {"mode", "length", "style", "orient", "maximum"},
    "Separator": {"orient"},
    "Scrollbar": {"orient", "command"},
    "Text": {"width", "height", "wrap", "relief", "borderwidth", "background", "foreground",
             "font", "state", "yscrollcommand"},
    "Toplevel": {"background"},
    "Canvas": set(),
}
STATES = {
    "Entry": {"normal", "disabled", "readonly"},
    "Combobox": {"normal", "disabled", "readonly"},
    "Spinbox": {"normal", "disabled", "readonly"},
}
OPTION_VALUES = {
    "side": {"left", "right", "top", "bottom"},
    "fill": {"x", "y", "both", "none"},
    "anchor": {"n", "s", "e", "w", "ne", "nw", "se", "sw", "center"},
    "wrap": {"none", "char", "word"},
    "orient": {"horizontal", "vertical"},
    "justify": {"left", "center", "right"},
    "mode": {"determinate", "indeterminate"},
    "relief": {"flat", "raised", "sunken", "groove", "ridge", "solid"},
}


def check_values(options):
    """Reject option values that Tk would refuse (the names are checked by the caller)."""

    for name, allowed in OPTION_VALUES.items():
        if name in options:
            assert options[name] in allowed, f"{name}={options[name]!r}"
    if "sticky" in options:
        sticky = options["sticky"]
        assert isinstance(sticky, str) and set(sticky) <= set("nsew"), f"sticky={sticky!r}"
        assert len(set(sticky)) == len(sticky), f"sticky={sticky!r}"
    if "expand" in options:
        assert isinstance(options["expand"], bool), f"expand={options['expand']!r}"
    for name in ("padx", "pady", "ipadx", "ipady", "width", "height", "wraplength", "length",
                 "row", "column", "columnspan", "rowspan", "borderwidth"):
        value = options.get(name)
        if value is None:
            continue
        parts = value if isinstance(value, tuple) else (value,)
        assert 1 <= len(parts) <= 2 and all(
            isinstance(part, int) and not isinstance(part, bool) and part >= 0 for part in parts
        ), f"{name}={value!r}"
    for name in ("command", "yscrollcommand"):
        assert options.get(name) is None or callable(options[name]), f"{name} is not callable"
    for name in ("textvariable", "variable"):
        assert options.get(name) is None or isinstance(options[name], FakeVariable), name
    if "values" in options:
        assert all(isinstance(value, str) for value in options["values"]), "values must be strings"


class FakeVariable:
    def __init__(self, master=None, value=None):
        self._value = value
        self._callbacks = []

    def get(self):
        return self._value

    def set(self, value):
        self._value = value
        for callback in list(self._callbacks):
            callback("name", "", "write")

    def trace_add(self, mode, callback):
        assert mode == "write"
        self._callbacks.append(callback)


class FakeWidget:
    kind = "Frame"
    scheduled: dict = {}  # pending ``after`` jobs of all widgets: {job id: callback}
    jobs = 0

    def __init__(self, master=None, **options):
        self._check(options)
        self.master = master
        self.options = dict(options)
        self._manager = None
        self._child_manager = None
        self.bindings = {}
        self.text = ""
        self.alive = True

    def _check(self, options):
        unknown = set(options) - WIDGET_OPTIONS[self.kind]
        assert not unknown, f"{self.kind} does not accept {sorted(unknown)}"
        if "state" in options:
            allowed = STATES.get(self.kind, {"normal", "disabled"})
            assert options["state"] in allowed, f"{self.kind} state={options['state']!r}"
        check_values(options)

    def _manage(self, manager, options, allowed):
        unknown = set(options) - allowed
        assert not unknown, f"{manager}() does not accept {sorted(unknown)}"
        check_values(options)
        assert self._manager in (None, manager), f"{self.kind} managed by {self._manager} and {manager}"
        owner = self.master
        if owner is not None and isinstance(owner, FakeWidget):
            assert owner._child_manager in (None, manager), (
                f"{manager}() used in a container already managed by {owner._child_manager}"
            )
            owner._child_manager = manager
        self._manager = manager

    def grid(self, **options):
        self._manage("grid", options, GRID_OPTIONS)

    def grid_remove(self):
        assert self._manager == "grid"

    def pack(self, **options):
        self._manage("pack", options, PACK_OPTIONS)

    def configure(self, **options):
        self._check(options)
        self.options.update(options)

    def columnconfigure(self, index, weight=0):
        assert isinstance(index, int)

    rowconfigure = columnconfigure

    def bind(self, sequence, callback, add=None):
        self.bindings[sequence] = callback

    def winfo_toplevel(self):
        return self

    def winfo_exists(self):
        return self.alive

    def after(self, delay, callback):
        assert self.alive, "after() on a destroyed widget"
        FakeWidget.jobs += 1
        job = f"job{FakeWidget.jobs}"
        FakeWidget.scheduled[job] = callback
        return job

    def after_cancel(self, job):
        assert str(job).startswith("job")
        FakeWidget.scheduled.pop(job, None)

    def lift(self):
        pass

    def destroy(self):
        self.alive = False


def widget(name):
    return type(name, (FakeWidget,), {"kind": name})


class FakeCombobox(FakeWidget):
    kind = "Combobox"

    def current(self):
        values = list(self.options.get("values", ()))
        value = self.options["textvariable"].get()
        return values.index(value) if value in values else -1


class FakeText(FakeWidget):
    kind = "Text"

    def insert(self, index, text):
        assert self.options.get("state", "normal") == "normal", "insert into a disabled Text"
        self.text += text

    def delete(self, first, last):
        assert self.options.get("state", "normal") == "normal", "delete in a disabled Text"
        self.text = ""

    def yview(self, *args):
        pass


class FakeScrollbar(FakeWidget):
    kind = "Scrollbar"

    def set(self, *args):
        pass


class FakeProgressbar(FakeWidget):
    kind = "Progressbar"
    running = False

    def start(self, interval=50):
        self.running = True

    def stop(self):
        self.running = False


class FakeToplevel(FakeWidget):
    kind = "Toplevel"

    def __init__(self, master=None, **options):
        super().__init__(None, **options)
        self.parent = master
        self.titles = []

    def title(self, text):
        self.titles.append(text)

    def geometry(self, text):
        assert "x" in text

    def minsize(self, width, height):
        pass

    def protocol(self, name, callback):
        pass

    def wm_overrideredirect(self, flag):
        pass

    def wm_geometry(self, text):
        pass

    def withdraw(self):
        pass

    def mainloop(self):
        pass


class FakeCanvas:
    def __init__(self, figure, master=None):
        from matplotlib.backends.backend_agg import FigureCanvasAgg

        self.figure = figure
        self.agg = FigureCanvasAgg(figure)
        self.widget = widget("Canvas")(master)
        self.draws = 0
        self.callbacks = {}

    def get_tk_widget(self):
        return self.widget

    def draw_idle(self):
        self.agg.draw()
        self.draws += 1

    def mpl_connect(self, name, callback):
        self.callbacks[name] = callback


class FakeToolbar(FakeWidget):
    def __init__(self, canvas, master, pack_toolbar=True):
        super().__init__(master)
        self.mode = ""

    def update(self):
        pass

    def pan(self):
        self.mode = "" if self.mode == "pan/zoom" else "pan/zoom"

    def zoom(self):
        self.mode = "" if self.mode == "zoom rect" else "zoom rect"


class Dialogs:
    """Stand-in for tkinter.filedialog and tkinter.messagebox."""

    def __init__(self):
        self.errors = []
        self.answers = []
        self.questions = []
        self.confirm = False

    def showerror(self, title, message, parent=None):
        self.errors.append((title, message))

    def askyesno(self, title, message, parent=None):
        self.questions.append(message)
        return self.confirm

    def _answer(self, **options):
        for name, pattern in options.get("filetypes", ()):
            assert isinstance(name, str) and isinstance(pattern, str) and "*.*" not in pattern
        answer = self.answers.pop(0) if self.answers else ""
        return answer() if callable(answer) else answer  # a callable acts while the dialog is open

    askopenfilename = asksaveasfilename = _answer


@pytest.fixture
def fake_gui(monkeypatch):
    monkeypatch.delenv("CASTEM_PATH", raising=False)  # version "99" must stay unresolved
    monkeypatch.setenv("CASTEM_BACKEND", "native")  # no WSL lookup in these tests
    dialogs = Dialogs()
    tk = types.ModuleType("tkinter")
    ttk = types.ModuleType("tkinter.ttk")
    tk.Misc = FakeWidget
    tk.Variable = FakeVariable
    tk.StringVar = tk.BooleanVar = FakeVariable
    tk.Text = FakeText
    tk.Toplevel = FakeToplevel
    tk.Tk = FakeToplevel
    for name in ("Frame", "LabelFrame", "Label", "Entry", "Checkbutton", "Radiobutton", "Button",
                 "Spinbox", "Separator"):
        setattr(ttk, name, widget(name))
    ttk.Combobox, ttk.Scrollbar, ttk.Progressbar = FakeCombobox, FakeScrollbar, FakeProgressbar
    filedialog = types.ModuleType("tkinter.filedialog")
    filedialog.askopenfilename = dialogs.askopenfilename
    filedialog.asksaveasfilename = dialogs.asksaveasfilename
    messagebox = types.ModuleType("tkinter.messagebox")
    messagebox.showerror = dialogs.showerror
    messagebox.askyesno = dialogs.askyesno
    tk.ttk, tk.filedialog, tk.messagebox = ttk, filedialog, messagebox
    backend = types.ModuleType("matplotlib.backends.backend_tkagg")
    backend.FigureCanvasTkAgg = FakeCanvas
    backend.NavigationToolbar2Tk = FakeToolbar
    for name, module in {
        "tkinter": tk,
        "tkinter.ttk": ttk,
        "tkinter.filedialog": filedialog,
        "tkinter.messagebox": messagebox,
        "matplotlib.backends.backend_tkagg": backend,
    }.items():
        monkeypatch.setitem(sys.modules, name, module)
    FakeWidget.scheduled = {}
    module = importlib.reload(gui)
    try:
        yield module, dialogs
    finally:
        monkeypatch.undo()
        importlib.reload(gui)


def run_scheduled():
    """Run the callbacks the code registered with ``after`` (each once)."""

    pending, FakeWidget.scheduled = list(FakeWidget.scheduled.values()), {}
    for callback in pending:
        callback()


def pending_jobs(owner):
    """The ``after`` callbacks still scheduled that belong to ``owner``."""

    return [call for call in FakeWidget.scheduled.values() if getattr(call, "__self__", None) is owner]


def surface_source():
    from dem_crack_mesher.surface.surface_generation import SurfaceSource

    names = ("xrange", "yrange", "zfit_zmin", "zfit_zmax")
    files = [INPUT / f"{name}_{STEM}.csv" for name in names]
    return SurfaceSource(mode="csv", csv_x=files[0], csv_y=files[1], csv_zmin=files[2], csv_zmax=files[3])


def finish(panel):
    panel.worker.join(timeout=300)
    assert not panel.worker.is_alive()
    panel.winfo_exists = lambda: False  # one pass over the queue, no rescheduling
    panel._poll_worker()


def test_panel_and_results_window_without_a_display(fake_gui, tmp_path):
    module, dialogs = fake_gui
    logs = []
    panel = module.LCLPanel(
        FakeWidget(),
        surface_source=surface_source,
        workdir_provider=lambda: tmp_path,
        castem_version_provider=lambda: "99",
        log=logs.append,
    )
    for thread, _result in list(panel._castem_lookups.values()):
        thread.join(timeout=60)  # the Cast3M lookup runs off the Tk thread
    run_scheduled()  # first eta preview, Cast3M status
    assert panel.preview_canvas.draws == 1 and panel.eta_status_var.get() == ""
    assert panel.vars["castem_version"].get() == "99"
    assert panel.castem_radio.options["state"] == "disabled"
    assert "not found" in panel.castem_status_var.get()
    assert panel.settings() == LCLSettings(castem_version="99")
    assert panel.inlet_temperature_entry.options["state"] == "disabled"
    assert panel.density_entry.options["state"] == "disabled"

    # every eta mode shows its own inputs and redraws the preview
    for mode in module.ETA_MODES:
        panel.vars["eta_mode"].set(mode)
        assert panel.eta_note_var.get() == module.ETA_MODE_NOTES[mode]
    panel.vars["eta_mode"].set("expression")
    panel.vars["eta_expression"].set("min(1, (e_um/")  # being typed: reported, not raised
    run_scheduled()
    assert "not a valid expression" in panel.eta_status_var.get()
    panel.vars["eta_expression"].set("min(1, (e_um/150)**1.2)")
    panel.vars["anisotropic"].set(True)
    panel.vars["eta_y"].set("0.5")
    assert panel.eta_y_entry.options["state"] == "normal"
    run_scheduled()
    assert panel.eta_status_var.get() == ""
    panel.vars["thermal"].set(True)
    assert panel.inlet_temperature_entry.options["state"] == "normal"
    panel.vars["thermal"].set(False)
    panel.vars["fluid"].set("incompressible")
    assert panel.density_entry.options["state"] == "normal"
    panel.vars["fluid"].set("ideal_gas")

    # invalid input: a message box, no thread
    panel.vars["inlet_pressure"].set("")
    panel.run()
    assert dialogs.errors and "Inlet pressure is empty" in dialogs.errors[-1][1]
    assert panel.worker is None
    dialogs.errors.clear()
    panel.vars["inlet_pressure"].set("111325, 201325")
    panel.vars["write_figures"].set(False)

    panel.check_surface()
    assert panel.run_button.options["state"] == "disabled" and panel.progress.running
    finish(panel)
    assert "49 x 49 cells" in panel.surface_status_var.get()
    assert panel.run_button.options["state"] == "normal" and not panel.progress.running
    run_scheduled()

    panel.convergence()
    finish(panel)
    assert "GRID CONVERGENCE" in panel.summary_text.text
    assert any("apparent order" in line for line in logs)

    panel.run()
    finish(panel)
    assert not dialogs.errors
    result = panel.last_result
    assert result is not None and len(result.cases) == 2
    assert panel.last_directory == tmp_path / "lcl_results"
    assert (panel.last_directory / "lcl_results.h5").is_file()
    assert "LOAD  P_in = 201325" in panel.summary_text.text
    assert "Done:" in panel.status_var.get()
    assert any("mass flow" in line for line in logs)

    # the results window opened by itself; walk through every view
    window = panel.post_window
    assert window is not None and window.canvas.draws >= 1
    assert window.status_var.get() == ""
    assert "eta_y" in window.summary_text.text
    assert window.case_var.get().startswith("2:")
    labels = window.field_combo.options["values"]
    assert "Pressure" in labels and "Temperature" in labels and "Velocity magnitude" in labels
    for kind in module.PLOT_KINDS:
        window.plot_var.set(kind)
        window._redraw()
        assert window.status_var.get() == "", (kind, window.status_var.get())
    window.plot_var.set(module.PLOT_KINDS[0])
    for label in labels:
        window.field_var.set(label)
        window._redraw()
        assert window.status_var.get() == "", (label, window.status_var.get())
    window.field_var.set("Velocity magnitude")
    window.cmap_var.set("magma")
    window.log_var.set(True)
    window.case_var.set(window.case_combo.options["values"][0])
    window._schedule_redraw()
    run_scheduled()
    assert "P_in = 111325" in window.summary_text.text and "P_in = 201325" not in window.summary_text.text

    # hover readout
    axis = window.figure.axes[0]
    event = types.SimpleNamespace(inaxes=axis, xdata=0.0, ydata=0.0)
    window.canvas.callbacks["motion_notify_event"](event)
    assert "Velocity magnitude =" in window.status_var.get() and "m/s" in window.status_var.get()
    window.canvas.callbacks["motion_notify_event"](types.SimpleNamespace(inaxes=None, xdata=None, ydata=None))

    # exports
    dialogs.answers = [str(tmp_path / "speed.csv"), str(tmp_path / "speed.png"), ""]
    window._export_field()
    exported = np.loadtxt(tmp_path / "speed.csv", delimiter=",")
    assert np.allclose(exported, result.cases[0].cell_fields["speed"], equal_nan=True)
    window._save_figure()
    assert (tmp_path / "speed.png").stat().st_size > 2000
    window._save_figure()  # cancelled dialog
    dialogs.answers = [str(panel.last_directory / "lcl_results.h5")]
    window._open_other()
    assert not dialogs.errors and window.directory == panel.last_directory

    # a calculation that finishes while a save dialog is open must not change what is saved
    from dem_crack_mesher.flow.lcl_flow import solve_lcl as solve

    grid_x, grid_y = np.linspace(0.0, 1.0, 5), np.linspace(0.0, 1.0, 5)
    lower, upper = np.zeros((5, 5)), np.full((5, 5), 1.0e-4)
    other = solve(grid_x, grid_y, lower, upper)  # one load only
    window.case_var.set(window.case_combo.options["values"][1])
    window._redraw()
    current = window.result  # read back from the files by 'Open other results'
    shown = current.cases[1].cell_fields["speed"]

    def finishes_meanwhile():
        window.set_result(other, None)
        assert window.result is current  # deferred while the dialog is open
        return str(tmp_path / "race.csv")

    dialogs.answers = [finishes_meanwhile]
    window._export_field()
    assert not dialogs.errors
    assert np.allclose(np.loadtxt(tmp_path / "race.csv", delimiter=","), shown, equal_nan=True)
    assert "P_in = 201325 Pa" in (tmp_path / "race.csv").read_text(encoding="utf-8").splitlines()[0]
    assert window.result is other and window.directory is None  # shown once the file is written
    assert window.folder_button.options["state"] == "disabled"
    dialogs.answers = [lambda: (window.set_result(current, panel.last_directory), "")[1]]
    window._save_figure()  # cancelled dialog: the pending result is still applied
    assert window.result is current and window.directory == panel.last_directory

    # a redraw switches the toolbar tool off (new axes would not know it is active)
    for tool in ("pan/zoom", "zoom rect"):
        window.toolbar.mode = tool
        window._redraw()
        assert window.toolbar.mode == ""

    # the Workbench asks before closing while a calculation runs
    assert panel.confirm_close() and not dialogs.questions
    finished_worker, panel.worker = panel.worker, types.SimpleNamespace(is_alive=lambda: True)
    assert panel.confirm_close() is False and "still running" in dialogs.questions[-1]
    dialogs.confirm = True
    assert panel.confirm_close() is True
    panel.worker = finished_worker

    # 'Post-process results' reuses the open window; after a restart it reads the files
    panel.postprocess()
    assert panel.post_window is window
    fresh = module.LCLPanel(
        FakeWidget(), surface_source=surface_source, workdir_provider=lambda: tmp_path
    )
    fresh.postprocess()
    assert fresh.last_result is not None and fresh.post_window is not None
    assert not dialogs.errors
    empty = module.LCLPanel(
        FakeWidget(), surface_source=surface_source, workdir_provider=lambda: tmp_path / "none"
    )
    empty.postprocess()  # nothing on disk and the dialog is cancelled
    assert empty.post_window is None
    empty.worker = types.SimpleNamespace(is_alive=lambda: True)
    dialogs.answers = [str(panel.last_directory / "lcl_results.h5")]
    empty.postprocess()  # a run is writing: no file is read, no dialog is opened
    assert empty.post_window is None and len(dialogs.answers) == 1
    assert "results open when it finishes" in empty.status_var.get()
    empty.worker, dialogs.answers = None, []
    dialogs.answers = [str(tmp_path / "speed.csv")]
    empty.postprocess()  # not a result file
    assert dialogs.errors and empty.post_window is None
    dialogs.errors.clear()

    # settings files through the dialogs
    dialogs.answers = [str(tmp_path / "saved.ini")]
    panel._save_settings()
    dialogs.answers = [str(tmp_path / "saved.ini")]
    fresh._load_settings()
    assert fresh.settings() == panel.settings()
    assert fresh.vars["eta_mode"].get() == "power law"
    assert not dialogs.errors

    # a table given relative to the working folder is still drawn from the results
    (tmp_path / "eta.csv").write_text("0, 0.2\n5e-5, 0.6\n3e-4, 1\n", encoding="utf-8")
    fresh.vars["eta_mode"].set("table")
    fresh.vars["eta_table"].set("eta.csv")
    fresh.vars["write_figures"].set(False)
    fresh.run()
    finish(fresh)
    assert not dialogs.errors and fresh.last_result.eta_table is not None
    table_window = fresh.post_window
    table_window.plot_var.set(module.PLOT_KINDS[5])
    table_window._redraw()
    assert table_window.status_var.get() == ""
    reloaded = module.load_results(fresh.last_directory)
    assert np.array_equal(reloaded.eta_table.eta, [0.2, 0.6, 1.0])
    table_window.set_result(reloaded, fresh.last_directory)
    assert table_window.status_var.get() == ""

    # closing cancels the timers: nothing may fire on a destroyed widget
    table_window._schedule_redraw()
    assert pending_jobs(table_window)
    table_window.destroy()
    assert not pending_jobs(table_window) and table_window._redraw_job is None
    fresh._schedule_preview()
    assert pending_jobs(fresh)
    fresh.destroy()
    assert not pending_jobs(fresh) and fresh._poll_job is None and fresh._preview_job is None
    run_scheduled()  # whatever is left belongs to live widgets and runs cleanly

    # a failing run is reported and leaves the panel usable
    panel.vars["eta_mode"].set("expression")
    panel.vars["eta_expression"].set("-1")
    panel.run()
    finish(panel)
    assert dialogs.errors and "negative" in dialogs.errors[-1][1]
    assert panel.run_button.options["state"] == "normal" and panel.status_var.get() == "Failed."


def test_real_tk_panel_when_a_display_exists(tmp_path):
    import tkinter as tk

    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    try:
        root.withdraw()
        panel = gui.LCLPanel(root, surface_source=surface_source, workdir_provider=lambda: tmp_path)
        panel.pack(fill="both", expand=True)
        root.update()
        panel.vars["eta_mode"].set("power law")
        panel.vars["write_figures"].set(False)
        panel.auto_open_var.set(True)
        panel.run()
        panel.worker.join(timeout=300)
        for _ in range(20):
            root.update()
            root.after(60)
        assert panel.last_result is not None and panel.post_window is not None
        for kind in gui.PLOT_KINDS:
            panel.post_window.plot_var.set(kind)
            panel.post_window._redraw()
            root.update()
            assert panel.post_window.status_var.get() == ""
    finally:
        root.destroy()


def test_workbench_embeds_the_panel(fake_gui, tmp_path, monkeypatch):
    """The 'LCL flow' tab is wired to the Workbench surface, folder, version and log."""

    from dem_crack_mesher.app import castem_pipeline_gui_scientific as workbench

    module, dialogs = fake_gui
    monkeypatch.setattr(workbench, "LCLPanel", module.LCLPanel)
    logs = []
    protocols, closed = {}, []
    app = types.SimpleNamespace(
        lcl_tab=FakeWidget(),
        _surface_source_from_ui=surface_source,
        _preflight_workdir=lambda: tmp_path,
        castem_version_var=FakeVariable(value="26"),
        _log=logs.append,
        protocol=protocols.__setitem__,
        destroy=lambda: closed.append(True),
    )
    app._close_window = types.MethodType(workbench.ScientificApp._close_window, app)
    workbench.ScientificApp._build_lcl_tab(app)
    panel = app.lcl_panel
    # closing the Workbench is guarded while a calculation runs
    panel.worker = types.SimpleNamespace(is_alive=lambda: True)
    protocols["WM_DELETE_WINDOW"]()
    assert not closed and dialogs.questions
    panel.worker = None
    protocols["WM_DELETE_WINDOW"]()
    assert closed == [True]
    assert isinstance(panel, module.LCLPanel) and panel._manager == "pack"
    assert panel.vars["castem_version"].get() == "26"
    panel.vars["write_figures"].set(False)
    panel.vars["write_csv"].set(False)
    panel.auto_open_var.set(False)
    panel.run()
    finish(panel)
    assert not dialogs.errors and panel.post_window is None
    assert (tmp_path / "lcl_results" / "lcl_results.h5").is_file()
    assert any("mass flow" in line for line in logs)
    source = Path(workbench.__file__).read_text(encoding="utf-8")
    assert 'self.notebook.add(self.lcl_tab, text="LCL flow")' in source
    assert "self._build_lcl_tab()" in source


def test_standalone_results_window(fake_gui, tmp_path):
    module, dialogs = fake_gui
    grid_x, grid_y = np.linspace(0.0, 1.0, 5), np.linspace(0.0, 1.0, 5)
    surface = types.SimpleNamespace(
        x=grid_x, y=grid_y, zmin=np.zeros((5, 5)), zmax=np.full((5, 5), 1.0e-4)
    )
    from dem_crack_mesher.flow.lcl_flow import run_lcl

    run_lcl(surface, LCLSettings(write_figures=False, write_csv=False), tmp_path)
    assert module.main([str(tmp_path / "lcl_results")]) == 0
    assert module.main([str(tmp_path / "lcl_results" / "lcl_results.h5")]) == 0
    assert not dialogs.errors
    assert module.main([str(tmp_path / "nowhere")]) == 1  # reported in a dialog, not a traceback
    assert dialogs.errors and "No LCL result file" in dialogs.errors[-1][1]
    (tmp_path / "other.h5").write_bytes(b"not an HDF5 file")
    assert module.main([str(tmp_path / "other.h5")]) == 1 and len(dialogs.errors) == 2
    assert module.main([]) == 1  # cancelled file dialog
