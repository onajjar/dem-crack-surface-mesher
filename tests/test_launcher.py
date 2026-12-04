"""The one entry point: ``python dem_crack_mesher.py [COMMAND] [ARGUMENTS]``."""

from __future__ import annotations

import importlib
import subprocess
import sys
from pathlib import Path

import pytest

from dem_crack_mesher import cli

ROOT = Path(__file__).resolve().parents[1]


def test_the_repository_folder_holds_one_python_file() -> None:
    assert sorted(path.name for path in ROOT.glob("*.py")) == ["dem_crack_mesher.py"]


@pytest.mark.parametrize("command", sorted(cli.COMMANDS))
def test_every_command_names_a_module_with_a_main(command: str) -> None:
    module = importlib.import_module(cli.COMMANDS[command][0])
    assert callable(module.main)


def test_help_lists_every_command(capsys) -> None:
    assert cli.main(["--help"]) == 0
    printed = capsys.readouterr().out
    assert all(command in printed for command in cli.COMMANDS)


def test_an_unknown_command_is_refused(capsys) -> None:
    assert cli.main(["bogus"]) == 2
    assert "unknown command: bogus" in capsys.readouterr().err


def test_a_command_gets_only_its_own_arguments(monkeypatch) -> None:
    runner = importlib.import_module("dem_crack_mesher.flow.openfoam_runner")
    seen: list[list[str]] = []
    monkeypatch.setattr(sys, "argv", ["dem_crack_mesher.py"])
    monkeypatch.setattr(runner, "main", lambda: seen.append(list(sys.argv)) or 0)
    assert cli.main(["openfoam-run", "case", "--report", "run.json"]) == 0
    assert seen == [["dem_crack_mesher.py openfoam-run", "case", "--report", "run.json"]]


def test_no_command_or_an_option_goes_to_the_workbench(monkeypatch) -> None:
    workbench = importlib.import_module(cli.WORKBENCH)
    calls: list[list[str]] = []
    monkeypatch.setattr(sys, "argv", ["dem_crack_mesher.py"])
    monkeypatch.setattr(workbench, "main", lambda argv: calls.append(argv) or 0)
    assert cli.main([]) == 0
    assert cli.main(["--headless", "run.ini", "--validate-only"]) == 0
    assert calls == [[], ["--headless", "run.ini", "--validate-only"]]


def test_the_launcher_runs_from_another_folder(tmp_path: Path) -> None:
    completed = subprocess.run(
        [sys.executable, str(ROOT / "dem_crack_mesher.py"), "headless", "--help"],
        cwd=tmp_path, capture_output=True, text=True, timeout=120, check=False,
    )
    assert completed.returncode == 0, completed.stderr
    assert "dem_crack_mesher.py headless" in completed.stdout


def test_the_fitting_files_keep_their_bare_imports() -> None:
    """deap_crack_surface.py stays byte-identical, so its bare imports must resolve."""

    code = (
        "import sys\n"
        "import dem_crack_mesher.surface.deap_crack_surface\n"
        "for name in ('matlab_floating_point', 'matlab_lapack'):\n"
        "    assert sys.modules[name] is sys.modules['dem_crack_mesher.surface.' + name]\n"
    )
    completed = subprocess.run(
        [sys.executable, "-c", code], cwd=ROOT, capture_output=True, text=True,
        timeout=120, check=False,
    )
    assert completed.returncode == 0, completed.stderr
