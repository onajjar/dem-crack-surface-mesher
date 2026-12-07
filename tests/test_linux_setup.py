from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SETUP_SCRIPT = ROOT / "scripts" / "setup_linux.sh"
RUN_SCRIPT = ROOT / "scripts" / "run_linux.sh"


def test_linux_setup_is_repository_relative_and_accepts_conda_python() -> None:
    script = SETUP_SCRIPT.read_text(encoding="utf-8")
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    linux_guide = (ROOT / "docs" / "linux.md").read_text(encoding="utf-8")

    assert '${BASH_SOURCE[0]}' in script
    assert '"python3.13" "python3.12" "python3.11" "python3.10" "python3" "python"' in script
    assert "PYTHON_BIN" in script
    assert "/home/" not in script
    assert "py -3.11 -m venv" not in readme
    assert "replace `python3` with `python`" in readme
    assert "PYTHON_BIN=python ./scripts/setup_linux.sh" in linux_guide
    assert "./scripts/setup_linux.sh --check-only" in linux_guide


@pytest.mark.skipif(os.name == "nt", reason="Bash setup is POSIX-specific")
def test_linux_setup_check_works_outside_the_repository(tmp_path: Path) -> None:
    environment = os.environ.copy()
    environment["PYTHON_BIN"] = sys.executable
    completed = subprocess.run(
        ["bash", str(SETUP_SCRIPT), "--check-only"],
        cwd=tmp_path,
        env=environment,
        check=False,
        capture_output=True,
        text=True,
        timeout=30,
    )

    assert completed.returncode == 0, completed.stderr
    assert f"Project root: {ROOT}" in completed.stdout
    assert "Setup check passed. No environment was created." in completed.stdout


def test_linux_launcher_runs_the_one_entry_point_from_the_venv() -> None:
    script = RUN_SCRIPT.read_text(encoding="utf-8")
    assert "${BASH_SOURCE[0]}" in script
    assert '"${project_dir}/.venv/bin/python"' in script
    assert '"${project_dir}/dem_crack_mesher.py" "$@"' in script
    carriage_return = b"\r"
    assert carriage_return not in RUN_SCRIPT.read_bytes() + SETUP_SCRIPT.read_bytes()


def test_setup_scripts_accept_exactly_the_python_versions_ci_tests() -> None:
    linux = SETUP_SCRIPT.read_text(encoding="utf-8")
    windows = (ROOT / "scripts" / "setup_windows.ps1").read_text(encoding="utf-8")
    ci = (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")

    assert "minimum_minor=10" in linux and "maximum_minor=13" in linux
    assert '$minimumVersion = [Version]"3.10"' in windows
    assert '$maximumVersion = [Version]"3.13"' in windows
    assert 'python-version: ["3.10", "3.13"]' in ci


@pytest.mark.skipif(os.name == "nt", reason="Bash setup is POSIX-specific")
def test_linux_setup_rejects_a_python_newer_than_the_pinned_builds(tmp_path: Path) -> None:
    fake = tmp_path / "python3.15"
    fake.write_text("#!/bin/sh\necho 3.15.2\nexit 3\n", encoding="utf-8")
    fake.chmod(0o755)
    environment = os.environ.copy()
    environment["PYTHON_BIN"] = str(fake)

    completed = subprocess.run(
        ["bash", str(SETUP_SCRIPT), "--check-only"],
        cwd=tmp_path, env=environment, check=False, capture_output=True, text=True, timeout=30,
    )

    assert completed.returncode == 1
    assert "Python 3.15.2 is not 3.10 to 3.13" in completed.stderr
    assert "uv python install 3.13" in completed.stderr


@pytest.mark.skipif(os.name == "nt", reason="Bash launcher is POSIX-specific")
def test_linux_launcher_refuses_an_unfinished_setup(tmp_path: Path) -> None:
    project = tmp_path / "project"
    (project / "scripts").mkdir(parents=True)
    (project / ".venv" / "bin").mkdir(parents=True)
    launcher = project / "scripts" / "run_linux.sh"
    launcher.write_bytes(RUN_SCRIPT.read_bytes())
    python = project / ".venv" / "bin" / "python"
    python.write_text("#!/bin/sh\necho started\n", encoding="utf-8")
    python.chmod(0o755)

    completed = subprocess.run(
        ["bash", str(launcher)], check=False, capture_output=True, text=True, timeout=30
    )

    assert completed.returncode == 2
    assert "setup did not finish" in completed.stderr
