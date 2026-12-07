from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import pytest

from dem_crack_mesher import cli
from dem_crack_mesher.app.castem_pipeline_headless import load_setup, validate_setup
from dem_crack_mesher.mesh.modes import DEFAULT_MESH_MODE, MESH_MODES, normalize_mesh_mode

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "examples" / "scientific-run.ini"


def test_the_python_mesher_is_the_default_and_one_of_two_modes() -> None:
    assert DEFAULT_MESH_MODE == "python_only"
    assert MESH_MODES == ("python_only", "castem")
    assert normalize_mesh_mode(None) == ("python_only", None)
    assert normalize_mesh_mode(" Castem ") == ("castem", None)


@pytest.mark.parametrize(
    ("old", "new"),
    (("python", "python_only"), ("reference", "castem"), ("baseline", "castem")),
)
def test_old_mode_names_map_to_the_current_modes_with_a_note(old: str, new: str) -> None:
    mode, note = normalize_mesh_mode(old)
    assert mode == new
    assert note and old in note


def _config_with_mode(tmp_path: Path, mode_line: str) -> Path:
    text = CONFIG.read_text(encoding="utf-8")
    assert "mode = python_only\n" in text
    config = tmp_path / "run.ini"
    config.write_text(
        text.replace("mode = python_only\n", mode_line, 1).replace("../", f"{ROOT.as_posix()}/"),
        encoding="utf-8",
    )
    return config


def test_headless_reads_the_removed_python_mode_as_the_python_mesher(tmp_path, capsys) -> None:
    setup = load_setup(_config_with_mode(tmp_path, "mode = python\n"))

    assert setup.mesh_mode == "python_only"
    assert "was removed" in capsys.readouterr().out


def test_headless_defaults_to_the_python_mesher_without_a_mode(tmp_path) -> None:
    assert load_setup(_config_with_mode(tmp_path, "")).mesh_mode == "python_only"


def test_headless_rejects_an_unknown_mode() -> None:
    setup = replace(load_setup(CONFIG), mesh_mode="bulk")

    with pytest.raises(ValueError, match="python_only or castem"):
        validate_setup(setup)


def test_the_cast3m_workflow_command_keeps_its_old_name() -> None:
    assert cli.COMMANDS["castem-gui"][0] == "dem_crack_mesher.castem.castem_workflow"
    assert cli.ALIASES["baseline-gui"] == "castem-gui"
    assert "baseline-gui" not in cli.COMMANDS
