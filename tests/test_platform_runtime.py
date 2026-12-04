from __future__ import annotations

import os
from pathlib import Path
from types import ModuleType

import pytest

from dem_crack_mesher.runtime import platform_runtime


def _executable(path: Path, text: str = "#!/bin/sh\nexit 0\n") -> Path:
    path.write_text(text, encoding="utf-8")
    path.chmod(0o755)
    return path


def test_castem_path_directory_resolves_native_launcher(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    launcher_name = "castem25.bat" if os.name == "nt" else "castem25"
    launcher = _executable(tmp_path / launcher_name)
    monkeypatch.setenv("CASTEM_PATH", str(tmp_path))

    assert platform_runtime.resolve_castem_exe("2025", platform_name=os.name) == launcher


def test_invalid_castem_override_has_actionable_error(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setenv("CASTEM_PATH", str(tmp_path / "missing"))

    with pytest.raises(FileNotFoundError, match="CASTEM_PATH"):
        platform_runtime.resolve_castem_exe("25", platform_name="posix")


def test_castem_version_remains_numeric() -> None:
    with pytest.raises(ValueError, match="numeric"):
        platform_runtime.resolve_castem_exe("latest", platform_name="posix")


def test_missing_env_shebang_interpreter_is_not_runnable(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    launcher = _executable(
        tmp_path / "gmsh",
        "#!/usr/bin/env unavailable-python\n",
    )
    monkeypatch.setattr(platform_runtime.shutil, "which", lambda _name: None)

    assert not platform_runtime._is_runnable_file(launcher, platform_name="posix")


def test_castem_command_preserves_windows_batch_form(tmp_path: Path) -> None:
    launcher = tmp_path / "castem25.bat"
    dgibi = tmp_path / "mesh.dgibi"

    assert platform_runtime.castem_command(
        launcher,
        dgibi,
        platform_name="nt",
    ) == ["cmd.exe", "/c", str(launcher), str(dgibi)]


def test_castem_command_runs_native_linux_launcher_directly(tmp_path: Path) -> None:
    launcher = _executable(tmp_path / "castem25")
    dgibi = tmp_path / "mesh.dgibi"

    assert platform_runtime.castem_command(
        launcher,
        dgibi,
        platform_name="posix",
    ) == [str(launcher), dgibi.name]


@pytest.mark.skipif(os.name == "nt", reason="requires a POSIX /bin/bash interpreter")
def test_castem_command_repairs_legacy_linux_wrapper_shebang(tmp_path: Path) -> None:
    launcher = _executable(tmp_path / "castem25", "#/bin/bash\nexit 0\n")
    dgibi = tmp_path / "mesh.dgibi"

    assert platform_runtime.castem_command(
        launcher,
        dgibi,
        platform_name="posix",
    ) == ["/bin/bash", str(launcher), dgibi.name]


def test_legacy_cmd_command_is_adapted_only_on_non_windows(tmp_path: Path) -> None:
    launcher = _executable(tmp_path / "castem25")
    dgibi = tmp_path / "mesh.dgibi"
    legacy = ["cmd.exe", "/c", str(launcher), str(dgibi)]

    assert platform_runtime.adapt_legacy_castem_command(
        legacy,
        platform_name="posix",
    ) == [str(launcher), dgibi.name]
    assert platform_runtime.adapt_legacy_castem_command(
        legacy,
        platform_name="nt",
    ) == legacy


def test_gmsh_is_resolved_from_path(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    executable_name = "gmsh.exe" if os.name == "nt" else "gmsh"
    gmsh = _executable(tmp_path / executable_name)
    monkeypatch.delenv("GMSH_PATH", raising=False)
    monkeypatch.setattr(
        platform_runtime.shutil,
        "which",
        lambda name: str(gmsh) if name == executable_name else None,
    )

    assert platform_runtime.resolve_gmsh_exe(platform_name=os.name) == gmsh


def test_immutable_module_resolvers_can_be_adapted_without_editing_it() -> None:
    legacy = ModuleType("legacy")

    platform_runtime.install_legacy_resolvers(legacy)

    assert legacy.resolve_castem_exe is platform_runtime.resolve_castem_exe
    assert legacy.resolve_gmsh_exe is platform_runtime.resolve_gmsh_exe


def test_h5py_problem_names_the_real_import_error(monkeypatch) -> None:
    import builtins
    import sys

    monkeypatch.delitem(sys.modules, "h5py", raising=False)
    real_import = builtins.__import__

    def blocked(name, *args, **kwargs):
        if name == "h5py":
            raise ImportError("DLL load failed while importing _errors: blocked by policy")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", blocked)
    monkeypatch.setattr(platform_runtime.os, "name", "nt")
    message = platform_runtime.h5py_problem()
    assert message is not None
    assert "DLL load failed" in message
    assert "environment-windows.yml" in message
