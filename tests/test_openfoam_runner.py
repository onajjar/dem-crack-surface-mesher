"""Running exported OpenFOAM cases (WSL on Windows, native on Linux)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from test_openfoam_export import _python_mesh

from dem_crack_mesher.flow import openfoam_export as of
from dem_crack_mesher.flow import openfoam_runner as runner


@pytest.mark.parametrize(
    ("bashrc", "expected"),
    [
        ("/opt/openfoam12/etc/bashrc", ("org", "12")),
        ("/opt/openfoam-dev/etc/bashrc", ("org", "dev")),
        ("/usr/lib/openfoam/openfoam2412/etc/bashrc", ("com", "v2412")),
        ("/home/me/OpenFOAM/OpenFOAM-v2406/etc/bashrc", ("com", "v2406")),
        ("/home/me/OpenFOAM/OpenFOAM-11/etc/bashrc", ("org", "11")),
        ("/somewhere/else/bashrc", ("unknown", "unknown")),
    ],
)
def test_installations_are_classified_from_their_path(bashrc, expected) -> None:
    assert runner.classify_bashrc(bashrc) == expected


def test_the_case_flavour_and_then_the_newest_version_win() -> None:
    candidates = [
        "/opt/openfoam11/etc/bashrc",
        "/usr/lib/openfoam/openfoam2412/etc/bashrc",
        "/opt/openfoam12/etc/bashrc",
    ]
    assert runner._choose(candidates, "org") == "/opt/openfoam12/etc/bashrc"
    assert runner._choose(candidates, "com") == "/usr/lib/openfoam/openfoam2412/etc/bashrc"
    assert runner._choose([], "org") is None


def _exported_case(tmp_path: Path, version: str = "org", solver: str = "rhoSimpleFoam") -> Path:
    source = of.mesh_from_python(_python_mesh(nx=5, ny=4, warp=0.0, chambers=False))
    settings = of.OpenFOAMSettings(solver=solver, openfoam_version=version, iterations=20)
    return of.export_openfoam(source, tmp_path / "case", settings).case_directory


@pytest.mark.parametrize("version", ["org", "com"])
def test_exported_cases_tell_their_flavour_and_solver(tmp_path: Path, version: str) -> None:
    case = _exported_case(tmp_path, version)
    assert runner.case_flavour(case) == version
    assert runner._solver_from_allrun(case) == ("foamRun" if version == "org" else "rhoSimpleFoam")
    assert b"\r" not in (case / "Allrun").read_bytes()


def test_flow_rates_are_read_from_post_processing(tmp_path: Path) -> None:
    for patch, value in (("inlet", "-1.5e-06"), ("outlet", "1.49e-06")):
        folder = tmp_path / "postProcessing" / f"flowRate_{patch}" / "0"
        folder.mkdir(parents=True)
        (folder / "surfaceFieldValue.dat").write_text(
            "# Time  sum(phi)\n1  0.1\n2  " + value + "\n", encoding="ascii"
        )
    assert runner.read_flow_rates(tmp_path) == {"inlet": -1.5e-06, "outlet": 1.49e-06}


def test_missing_openfoam_is_reported_clearly(tmp_path: Path, monkeypatch) -> None:
    case = _exported_case(tmp_path)
    monkeypatch.setattr(runner, "find_openfoam", lambda flavour=None, **kwargs: None)
    with pytest.raises(FileNotFoundError, match="OpenFOAM was not found"):
        runner.run_case(case, log=lambda message: None)
    with pytest.raises(FileNotFoundError, match="not an exported OpenFOAM case"):
        runner.run_case(tmp_path, log=lambda message: None)


def test_a_flavour_mismatch_is_refused(tmp_path: Path) -> None:
    case = _exported_case(tmp_path, "org")
    installation = runner.OpenFOAMInstallation(
        "wsl", "/usr/lib/openfoam/openfoam2412/etc/bashrc", "com", "v2412", "Ubuntu"
    )
    with pytest.raises(RuntimeError, match="exported for OpenFOAM.org"):
        runner.run_case(case, installation=installation, log=lambda message: None)


def test_run_summaries_are_strict_json() -> None:
    result = runner.OpenFOAMRun(
        case="c", installation={}, returncode=0, elapsed_seconds=1.0, completed=True,
        flow_rates={"inlet": float("nan"), "outlet": 1.0},
    )
    text = json.dumps(result.to_json(), allow_nan=False)
    assert json.loads(text)["flow_rates"] == {"inlet": None, "outlet": 1.0}


def test_a_silent_wsl_is_reported_as_such(monkeypatch) -> None:
    monkeypatch.setattr(runner.os, "name", "nt")
    monkeypatch.setattr(runner.platform_runtime, "wsl_distribution", lambda: "Ubuntu")

    def silent(*args, **kwargs):
        raise runner.subprocess.TimeoutExpired("wsl.exe", 60)

    monkeypatch.setattr(runner.platform_runtime, "run_wsl", silent)
    with pytest.raises(runner.WSLNotAnswering, match="first-run setup"):
        runner.find_openfoam()


@pytest.fixture(scope="session")
def openfoam_installation():
    """The installed OpenFOAM, looked up only when an end-to-end test runs."""

    try:
        found = runner.find_openfoam()
    except runner.WSLNotAnswering as exc:
        pytest.skip(str(exc))
    if found is None:
        pytest.skip("no OpenFOAM installation (WSL or native)")
    return found


def test_exported_case_runs_in_openfoam(tmp_path: Path, openfoam_installation) -> None:
    """End to end: export, run ./Allrun (through WSL on Windows), read the flow."""

    installed = openfoam_installation
    case = _exported_case(tmp_path, installed.flavour if installed.flavour != "unknown" else "org")
    result = runner.run_case(case, installation=installed, log=lambda message: None)
    assert result.completed, result.message
    assert result.final_time == "20"  # iterations of _exported_case, from the solver log
    assert "Mesh OK" in (case / "log.checkMesh").read_text(encoding="utf-8", errors="replace")
    assert result.flow_rates, "the flowRate function objects wrote no data"


def test_a_time_limit_stops_the_solver(tmp_path: Path, openfoam_installation) -> None:
    """The solver inside Linux stops too, not only the local wsl.exe/bash."""

    import time

    installed = openfoam_installation
    source = of.mesh_from_python(_python_mesh(nx=5, ny=4, warp=0.0, chambers=False))
    flavour = installed.flavour if installed.flavour != "unknown" else "org"
    settings = of.OpenFOAMSettings(
        solver="rhoSimpleFoam",
        openfoam_version=flavour,
        iterations=10_000_000,
        residual_tolerance=1.0e-30,  # never converges: only the time limit ends it
    )
    case = of.export_openfoam(source, tmp_path / "case", settings).case_directory
    result = runner.run_case(case, installation=installed, log=lambda message: None, timeout=8)
    assert not result.completed and result.returncode == -1
    solver_log = case / f"log.{runner._solver_from_allrun(case)}"
    size = solver_log.stat().st_size
    time.sleep(4)
    assert solver_log.stat().st_size == size, "the solver kept running after the time limit"
    assert not (case / runner.RUN_PID_FILE).exists()
