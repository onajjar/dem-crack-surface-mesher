"""Optional Cast3M backend of the local cubic law solver."""

import dataclasses
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pytest
from test_lcl_flow import plates, rough

from dem_crack_mesher.flow import lcl_castem
from dem_crack_mesher.flow import lcl_flow as lcl
from dem_crack_mesher.flow.lcl_flow import LCLSettings, solve_lcl

CASTEM_VERSION = next(
    (version for version in ("25", "26", "24", "23") if lcl_castem.find_castem(version)), None
)
_PROBE = {}


def _probe_castem() -> str | None:
    """``None`` when a trivial deck runs on the launcher the tests use, else the reason."""

    if CASTEM_VERSION is None:
        return "Cast3M is not installed"
    if "reason" not in _PROBE:
        _PROBE["reason"] = _run_probe_deck()
    return _PROBE["reason"]


def _run_probe_deck() -> str | None:
    executable, command = lcl_castem.castem_launcher(CASTEM_VERSION)
    output = ""
    with tempfile.TemporaryDirectory(prefix="lcl_castem_probe_") as folder:
        deck = Path(folder) / "probe.dgibi"
        deck.write_text("MESS 'PROBE_OK';\nFIN;\n", encoding="ascii", newline="\n")
        log = Path(folder) / "probe.log"
        try:
            # log to a file, not a pipe: a killed launcher's children would keep a pipe open
            with log.open("wb") as stream:
                subprocess.run(
                    command(deck),
                    cwd=folder,
                    stdin=subprocess.DEVNULL,
                    stdout=stream,
                    stderr=subprocess.STDOUT,
                    timeout=120,
                    env=dict(os.environ),
                    check=False,
                )
        except subprocess.TimeoutExpired:
            output = "timed out after 120 s\n"
        except OSError as exc:
            output = f"{type(exc).__name__}: {exc}\n"
        output += log.read_text(encoding="utf-8", errors="replace")
    # Cast3M echoes the deck, so the message itself must appear on a line without MESS.
    if any("PROBE_OK" in line and "MESS" not in line.upper() for line in output.splitlines()):
        return None
    # Keep readable lines only: the console banner is drawn with OEM box characters.
    readable = [
        text
        for text in (
            "".join(ch for ch in line if " " <= ch <= "~").strip(" |")
            for line in output.splitlines()
        )
        if sum(ch.isalpha() for ch in text) >= 3
    ]
    tail = "\n".join(readable[-8:]) or "(no output)"
    return (
        f"Cast3M launcher {executable} exists but could not run a trivial deck "
        f"(blocked or broken install?). Last output:\n{tail}"
    )


@pytest.fixture
def castem_runnable():
    reason = _probe_castem()
    if reason is not None:
        pytest.skip(reason)


def needs_castem(test):
    """A test that runs Cast3M: ``pytest -m castem`` selects these, ``-m "not castem"`` skips them."""

    return pytest.mark.castem(pytest.mark.usefixtures("castem_runnable")(test))


def test_deck_rendering():
    deck = lcl_castem.render_deck(7, 5, flow_axis=1, flow_sign=-1)
    assert "NXC = 7; NYC = 5;" in deck and "FDIR = 2; FSGN = -1;" in deck
    assert "@@" not in deck and deck.rstrip().endswith("FIN;")
    assert "FDIR = 1; FSGN = 1;" in lcl_castem.render_deck(2, 2, flow_axis=0, flow_sign=1)
    # GIBIANE reads 72 columns
    assert max(len(line) for line in deck.splitlines()) <= 72
    custom = lcl_castem.render_deck(3, 4, 0, 1, template="N = @@NXC@@ @@NYC@@ @@FIELD@@;")
    assert custom == "N = 3 4 lcl_phi;"
    with pytest.raises(ValueError, match="PLACEHOLDER"):
        lcl_castem.render_deck(3, 4, 0, 1, template="@@OTHER@@")


def test_log_parsing():
    text = "\n".join(
        [
            " $ *   CAST3M  VERSION ANNUELLE 2025.0   *",
            " MESH;        12 ;         6 ;        10 ;         4",
            " FACES;         3 ;         3",
            " RESULT;  1.0109186561348951E+00; -1.0109186561348944E+00;  0.0000000000000000E+00;  1.0000000000000000E+00",
            " DONE;",
        ]
    )
    parsed = lcl_castem._parse_log(text)
    assert parsed["done"] and parsed["mesh"] == (12, 6, 10, 4) and parsed["faces"] == (3, 3)
    assert parsed["result"][0] == pytest.approx(1.0109186561348951)
    assert "2025" in parsed["version"]
    assert not lcl_castem._parse_log(" ***** ERREUR  181 ***** dans l'operateur EXTR")["done"]


def test_missing_launcher_and_small_grids(tmp_path, monkeypatch):
    monkeypatch.delenv("CASTEM_PATH", raising=False)  # it overrides the version search
    monkeypatch.setenv("CASTEM_BACKEND", "native")  # a missing Windows launcher, not WSL
    assert lcl_castem.find_castem("99") is None
    ones = np.ones((1, 3))
    with pytest.raises(ValueError, match="2 x 2"):
        lcl_castem.solve_unit_problem(
            ones, 0 * ones, ones, ones > 0, np.ones(3), np.ones(1), 1, 1, tmp_path
        )
    cells = np.ones((3, 3))
    with pytest.raises(ValueError, match="no open cell"):
        lcl_castem.solve_unit_problem(
            cells, 0 * cells, cells, cells < 0, np.ones(3), np.ones(3), 1, 1, tmp_path
        )
    with pytest.raises((FileNotFoundError, ValueError, OSError)):
        solve_lcl(*plates(), LCLSettings(backend="castem", castem_version="99"))


def test_castem_is_skipped_when_nothing_percolates():
    x, y, zmin, zmax = plates()
    zmax = zmax.copy()
    zmax[10, :] = zmin[10, :]
    result = solve_lcl(x, y, zmin, zmax, LCLSettings(backend="castem", castem_version="99"))
    assert result.summary["backend"]["name"] == "python"
    assert any("Cast3M was not run" in message for message in result.summary["warnings"])


@needs_castem
@pytest.mark.parametrize("direction", ["+y", "-x"])
def test_castem_agrees_with_the_builtin_solver(tmp_path, direction):
    x, y, zmin, zmax = rough(contact=True)
    settings = LCLSettings(
        backend="castem",
        castem_version=CASTEM_VERSION,
        flow_direction=direction,
        eta="min(1, (e_um/150)**1.2)",
        eta_x="0.6",
        inlet_pressure="111325, 201325",
        write_csv=False,
        write_figures=False,
    )
    surface = type("Surface", (), {"x": x, "y": y, "zmin": zmin, "zmax": zmax})()
    result = lcl.run_lcl(surface, settings, tmp_path)
    backend = result.summary["backend"]
    assert backend["name"] == "castem"
    assert backend["relative_difference_to_python"] < 1e-9
    assert backend["max_potential_difference_to_python"] < 1e-9
    assert backend["reaction_balance_error"] < 1e-9
    assert backend["reaction_against_potential"] < 1e-9
    assert backend["elements"] == result.summary["grid"]["open_cells"] - result.summary["grid"]["isolated_cells"]
    python = solve_lcl(x, y, zmin, zmax, dataclasses.replace(settings, backend="python"))
    for mine, theirs in zip(result.cases, python.cases):
        assert mine.summary["mass_flow_kg_s"] == pytest.approx(
            theirs.summary["mass_flow_kg_s"], rel=1e-9
        )
        assert np.allclose(
            mine.node_fields["pressure"], theirs.node_fields["pressure"], rtol=1e-9, equal_nan=True
        )
    run = tmp_path / "lcl_results" / "castem" / "solve_0001"
    for name in ("lcl_darcy.dgibi", "lcl_darcy.log", "lcl_cells.csv", "lcl_phi.csv"):
        assert (run / name).is_file()
    assert lcl.load_results(tmp_path / "lcl_results").summary["backend"]["name"] == "castem"


@needs_castem
def test_castem_on_a_non_uniform_grid_and_in_the_thermal_loop():
    x = np.array([0.0, 0.01, 0.015, 0.04, 0.07, 0.11])
    y = np.array([0.0, 0.002, 0.01, 0.03, 0.031, 0.05])
    rng = np.random.default_rng(1)
    zmin = 1e-3 * rng.random((y.size, x.size))
    zmax = zmin + 1e-4 * (1.0 + rng.random(zmin.shape))
    settings = LCLSettings(backend="castem", castem_version=CASTEM_VERSION)
    result = solve_lcl(x, y, zmin, zmax, settings)
    assert result.summary["backend"]["relative_difference_to_python"] < 1e-9

    thermal = dataclasses.replace(
        settings, inlet_pressure="201325", inlet_temperature=400.0, viscosity_model="sutherland"
    )
    coupled = solve_lcl(x, y, zmin, zmax, thermal)
    reference = solve_lcl(x, y, zmin, zmax, dataclasses.replace(thermal, backend="python"))
    assert coupled.summary["backend"]["solves"] >= 2
    assert coupled.cases[0].summary["mass_flow_kg_s"] == pytest.approx(
        reference.cases[0].summary["mass_flow_kg_s"], rel=1e-8
    )


@needs_castem
def test_castem_custom_template_must_exist(tmp_path):
    settings = LCLSettings(
        backend="castem", castem_version=CASTEM_VERSION, castem_template="missing.dgibi"
    )
    with pytest.raises(FileNotFoundError, match="template"):
        solve_lcl(*plates(), settings, base_directory=tmp_path)
    (tmp_path / "deck.dgibi").write_text(lcl_castem.DECK_TEMPLATE, encoding="ascii")
    result = solve_lcl(
        *plates(),
        dataclasses.replace(settings, castem_template="deck.dgibi"),
        base_directory=tmp_path,
    )
    assert result.summary["backend"]["relative_difference_to_python"] < 1e-9


def test_template_can_be_written_for_editing(tmp_path, capsys):
    target = tmp_path / "deck.dgibi"
    assert lcl_castem.main([str(target)]) == 0
    assert target.read_text(encoding="ascii") == lcl_castem.DECK_TEMPLATE
    assert lcl_castem.main([str(target)]) == 1  # never overwrites
    assert lcl_castem.main([]) == 2
    capsys.readouterr()


@needs_castem
def test_a_deck_that_solves_another_problem_is_rejected(tmp_path):
    deck = lcl_castem.DECK_TEMPLATE.replace("F1 = DEPI B1 1.; F2 = DEPI B2 0.;", "F1 = DEPI B1 2.; F2 = DEPI B2 1.;")
    assert deck != lcl_castem.DECK_TEMPLATE
    (tmp_path / "shifted.dgibi").write_text(deck, encoding="ascii")
    settings = LCLSettings(
        backend="castem", castem_version=CASTEM_VERSION, castem_template="shifted.dgibi"
    )
    with pytest.raises(RuntimeError, match="phi = 1 on the inlet"):
        solve_lcl(*plates(), settings, base_directory=tmp_path)
    deck = lcl_castem.DECK_TEMPLATE.replace("'K22' (IPOL N22 XYA 'GRILL')", "'K22' (2. * (IPOL N22 XYA 'GRILL'))")
    assert deck != lcl_castem.DECK_TEMPLATE
    (tmp_path / "other.dgibi").write_text(deck, encoding="ascii")
    with pytest.raises(RuntimeError, match="another problem"):
        solve_lcl(
            *rough(), dataclasses.replace(settings, castem_template="other.dgibi"),
            base_directory=tmp_path,
        )


def test_the_deck_is_passed_to_the_windows_shell_by_name(monkeypatch, tmp_path):
    """``cmd.exe /c`` mangles a command line that holds two quoted paths."""

    launcher = tmp_path / "Program Files" / "castem25.bat"
    try:
        from dem_crack_mesher.runtime import platform_runtime
    except ImportError:  # Windows checkout: launcher rules of the baseline module
        from dem_crack_mesher.baseline import castem_pipeline_gui_t13 as baseline

        monkeypatch.setattr(baseline, "resolve_castem_exe", lambda version, **kwargs: launcher)
    else:
        native = platform_runtime.castem_command
        monkeypatch.setattr(platform_runtime, "resolve_castem_exe", lambda version, **kwargs: launcher)
        monkeypatch.setattr(
            platform_runtime,
            "castem_command",
            lambda executable, deck: native(executable, deck, platform_name="nt"),
        )
    executable, command = lcl_castem.castem_launcher("25")
    assert executable == launcher
    deck = tmp_path / "run folder" / "lcl_darcy.dgibi"
    assert command(deck) == ["cmd.exe", "/c", str(launcher), "lcl_darcy.dgibi"]
