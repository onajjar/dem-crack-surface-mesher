"""The WSL bridge of platform_runtime: discovery, wrapper and backend choice.

Everything that would start WSL is replaced by fakes, so these tests run on
any machine; the end-to-end checks live in test_openfoam_runner.py and
test_lcl_castem.py and run only where a Linux installation exists.
"""

from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

import pytest

from dem_crack_mesher.runtime import platform_runtime as pr


@pytest.fixture(autouse=True)
def _isolated(monkeypatch, tmp_path: Path):
    """No real WSL, no real Cast3M, a private state folder."""

    monkeypatch.setattr(pr, "state_directory", lambda: tmp_path / "state")
    monkeypatch.setattr(pr, "wsl_executable", lambda: Path(r"C:\Windows\System32\wsl.exe"))
    monkeypatch.setattr(pr, "to_wsl_path", lambda path, distribution=None: "/mnt/c/state/helper.sh")
    for name in ("CASTEM_PATH", pr.CASTEM_BACKEND_ENV, pr.WSL_DISTRO_ENV):
        monkeypatch.delenv(name, raising=False)
    pr.reset_wsl_cache()
    yield
    pr.reset_wsl_cache()


def _completed(stdout: str, returncode: int = 0) -> subprocess.CompletedProcess[str]:
    return subprocess.CompletedProcess(["wsl.exe"], returncode, stdout, "")


def test_wsl_output_is_decoded_from_utf16_or_utf8() -> None:
    assert pr._decode_output("Ubuntu\r\n".encode("utf-16-le")) == "Ubuntu\r\n"
    assert pr._decode_output("é\n".encode("utf-8")) == "é\n"
    assert pr._decode_output(b"") == ""


def test_distributions_list_default_first_and_skip_docker(monkeypatch) -> None:
    listing = (
        "  NAME                   STATE           VERSION\n"
        "  docker-desktop         Running         2\n"
        "  Debian                 Stopped         2\n"
        "* Ubuntu-24.04           Running         2\n"
    )
    monkeypatch.setattr(pr, "run_wsl", lambda *args, **kwargs: _completed(listing))
    assert pr.wsl_distributions() == ("Ubuntu-24.04", "Debian")
    assert pr.wsl_distribution() == "Ubuntu-24.04"
    monkeypatch.setenv(pr.WSL_DISTRO_ENV, "Debian")
    assert pr.wsl_distribution() == "Debian"


def test_no_distribution_means_no_wsl_backend(monkeypatch) -> None:
    monkeypatch.setattr(pr, "run_wsl", lambda *args, **kwargs: _completed("no distro", 1))
    assert pr.wsl_distributions() == ()
    assert pr.find_wsl_castem("25", "2025") is None


def test_linux_castem_is_found_by_the_shell_probe(monkeypatch) -> None:
    calls = []

    def fake_run(arguments, **kwargs):
        calls.append((arguments, kwargs))
        return _completed("welcome text\n/opt/cast3m/bin/castem25\n")

    monkeypatch.setattr(pr, "run_wsl", fake_run)
    assert pr.find_wsl_castem("25", "2025", "Ubuntu") == ("Ubuntu", "/opt/cast3m/bin/castem25")
    arguments, kwargs = calls[0]
    assert arguments[-2:] == ["25", "2025"]
    assert "castem$short" in kwargs["stdin_text"]


def test_a_timed_out_lookup_is_tried_again(monkeypatch) -> None:
    answers = [subprocess.TimeoutExpired("wsl.exe", 60), _completed("/opt/cast3m/bin/castem25\n")]

    def fake_run(arguments, **kwargs):
        answer = answers.pop(0)
        if isinstance(answer, Exception):
            raise answer
        return answer

    monkeypatch.setattr(pr, "run_wsl", fake_run)
    assert pr.find_wsl_castem("25", "2025", "Ubuntu") is None
    assert pr.find_wsl_castem("25", "2025", "Ubuntu") == ("Ubuntu", "/opt/cast3m/bin/castem25")


def test_a_silent_distribution_is_not_waited_for_twice(monkeypatch) -> None:
    calls = []

    def silent(command, **kwargs):
        calls.append(command)
        raise subprocess.TimeoutExpired(command, kwargs["timeout"])

    monkeypatch.setattr(pr, "run_captured", silent)
    for _ in range(2):
        with pytest.raises(subprocess.TimeoutExpired):
            pr.run_wsl(["--exec", "true"], distribution="Ubuntu", timeout=60)
    assert len(calls) == 1
    pr.reset_wsl_cache()
    with pytest.raises(subprocess.TimeoutExpired):
        pr.run_wsl(["--exec", "true"], distribution="Ubuntu", timeout=60)
    assert len(calls) == 2


def test_wrapper_runs_linux_castem_in_the_windows_run_folder(tmp_path: Path) -> None:
    wrapper = pr.wsl_castem_wrapper("25", "Ubuntu", "/opt/cast3m/bin/castem25")
    assert wrapper.name == "castem25-wsl.cmd"
    raw = wrapper.read_bytes()
    assert b"\r\n" in raw and raw.count(b"\n") == raw.count(b"\r\n")
    text = raw.decode("utf-8")
    assert '-d Ubuntu --cd "%CD%" --exec /bin/sh "/mnt/c/state/helper.sh"' in text
    assert '"/opt/cast3m/bin/castem25" %*' in text
    helper = (tmp_path / "state" / pr._LAUNCHER_HELPER).read_bytes()
    assert b"\r" not in helper and helper.startswith(b"#!/bin/sh\n")
    assert pr.describe_castem_launcher(wrapper) == {
        "backend": "wsl",
        "launcher": str(wrapper),
        "distribution": "Ubuntu",
        "linux_launcher": "/opt/cast3m/bin/castem25",
    }
    assert pr.describe_castem_launcher(Path("castem25.bat"))["backend"] == "native"
    # The wrapper is called like the native launcher.
    assert pr.castem_command(wrapper, Path("deck.dgibi"), platform_name="nt")[:3] == [
        "cmd.exe",
        "/c",
        str(wrapper),
    ]


def test_castem_path_can_name_a_wsl_launcher(monkeypatch) -> None:
    monkeypatch.setenv("CASTEM_PATH", "wsl:Debian:/home/me/CASTEM2025/bin/castem25")
    wrapper = pr.resolve_castem_exe("25", platform_name="nt")
    details = pr.describe_castem_launcher(wrapper)
    assert details["distribution"] == "Debian"
    assert details["linux_launcher"] == "/home/me/CASTEM2025/bin/castem25"
    with pytest.raises(ValueError):
        pr._parse_wsl_spec("castem25")


def _native(monkeypatch, tmp_path: Path) -> Path:
    launcher = tmp_path / "castem25.bat"
    launcher.write_text("@echo off\n", encoding="ascii")
    monkeypatch.setattr(pr, "_resolve_native_castem", lambda *args, **kwargs: launcher)
    return launcher


def test_native_launcher_that_runs_is_kept(monkeypatch, tmp_path: Path) -> None:
    native = _native(monkeypatch, tmp_path)
    monkeypatch.setattr(pr, "find_wsl_castem", lambda *a: ("Ubuntu", "/opt/castem25"))
    probes = []
    monkeypatch.setattr(pr, "probe_castem", lambda exe: probes.append(exe) or (True, "PROBE_OK"))
    assert pr.resolve_castem_exe("25", platform_name="nt") == native
    assert probes == [native]


def test_blocked_native_launcher_falls_back_to_wsl(monkeypatch, tmp_path: Path) -> None:
    native = _native(monkeypatch, tmp_path)
    monkeypatch.setattr(pr, "find_wsl_castem", lambda *a: ("Ubuntu", "/opt/castem25"))
    monkeypatch.setattr(pr, "probe_castem", lambda exe: (False, "blocked"))
    resolved = pr.resolve_castem_exe("25", platform_name="nt")
    assert resolved.name == "castem25-wsl.cmd"
    # Explicit choices win over the automatic one.
    monkeypatch.setenv(pr.CASTEM_BACKEND_ENV, "native")
    assert pr.resolve_castem_exe("25", platform_name="nt") == native
    monkeypatch.setenv(pr.CASTEM_BACKEND_ENV, "sideways")
    with pytest.raises(ValueError):
        pr.resolve_castem_exe("25", platform_name="nt")


def test_quick_resolution_never_probes(monkeypatch, tmp_path: Path) -> None:
    native = _native(monkeypatch, tmp_path)
    monkeypatch.setattr(pr, "find_wsl_castem", lambda *a: ("Ubuntu", "/opt/castem25"))
    monkeypatch.setattr(pr, "probe_castem", lambda exe: pytest.fail("probed"))
    assert pr.resolve_castem_exe("25", platform_name="nt", probe=False) == native


def test_without_wsl_castem_the_native_rules_apply(monkeypatch, tmp_path: Path) -> None:
    native = _native(monkeypatch, tmp_path)
    monkeypatch.setattr(pr, "find_wsl_castem", lambda *a: None)
    monkeypatch.setattr(pr, "probe_castem", lambda exe: pytest.fail("probed"))
    assert pr.resolve_castem_exe("25", platform_name="nt") == native
    monkeypatch.setenv(pr.CASTEM_BACKEND_ENV, "wsl")
    with pytest.raises(FileNotFoundError, match="CASTEM_BACKEND=wsl"):
        pr.resolve_castem_exe("25", platform_name="nt")


def test_probe_verdicts_are_cached_per_launcher(monkeypatch, tmp_path: Path) -> None:
    launcher = tmp_path / "castem25.bat"
    launcher.write_text("@echo off\n", encoding="ascii")
    assert pr.cached_castem_verdict(launcher) is None
    pr._store_castem_verdict(launcher, False, "blocked")
    assert pr.cached_castem_verdict(launcher) is False
    stored = json.loads((tmp_path / "state" / pr._PROBE_FILE).read_text(encoding="utf-8"))
    entry = next(iter(stored.values()))
    entry["checked"] -= 2 * 86400  # a "blocked" verdict expires after a day
    (tmp_path / "state" / pr._PROBE_FILE).write_text(json.dumps(stored), encoding="utf-8")
    assert pr.cached_castem_verdict(launcher) is None
    pr._store_castem_verdict(launcher, True, "PROBE_OK")
    launcher.write_text("@echo off\nrem changed\n", encoding="ascii")
    assert pr.cached_castem_verdict(launcher) is None  # a changed launcher is probed again


@pytest.mark.skipif(os.name != "nt", reason="cmd.exe launcher semantics")
def test_probe_reads_the_deck_message(tmp_path: Path, monkeypatch) -> None:
    fake = tmp_path / "castem25.bat"
    fake.write_text("@echo off\r\ntype %1\r\necho  PROBE_OK\r\n", encoding="ascii")
    runs, output = pr.probe_castem(fake, timeout=60)
    assert runs and "PROBE_OK" in output
    # Echoing the deck line is not running it.
    echo_only = tmp_path / "echo25.bat"
    echo_only.write_text("@echo off\r\ntype %1\r\nexit /b 1\r\n", encoding="ascii")
    assert pr.probe_castem(echo_only, timeout=60)[0] is False
    silent = tmp_path / "silent25.bat"
    silent.write_text("@echo off\r\nexit /b 1\r\n", encoding="ascii")
    assert pr.probe_castem(silent, timeout=60)[0] is False


@pytest.mark.skipif(os.name != "nt", reason="cmd.exe child-process semantics")
def test_a_timeout_returns_even_when_a_child_keeps_running(tmp_path: Path) -> None:
    """A child process holding the output open must not block the timeout."""

    import time

    script = tmp_path / "hang.cmd"
    script.write_text("@echo off\r\necho started\r\nping -n 60 127.0.0.1 > nul\r\n", encoding="ascii")
    started = time.perf_counter()
    with pytest.raises(subprocess.TimeoutExpired):
        pr.run_captured(["cmd.exe", "/c", str(script)], timeout=2)
    assert time.perf_counter() - started < 45
