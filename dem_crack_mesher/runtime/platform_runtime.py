"""Cross-platform executable discovery and process-launch helpers.

The Cast3M workflow module (``castem_workflow.py``, formerly T13) is immutable and contains Windows-only
launcher code.  Maintained entry points use this module to preserve that
workflow while selecting the native Cast3M, Gmsh, and desktop commands on
Windows, Linux, and macOS.
"""

from __future__ import annotations

import functools
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from types import ModuleType
from typing import Sequence


def _castem_versions(version: str) -> tuple[str, str]:
    raw = str(version).strip()
    if not raw.isdigit():
        raise ValueError("CASTEM version must be numeric (example: 25 or 2025).")
    short = raw[-2:]
    year = raw if len(raw) == 4 else f"20{short}"
    return short, year


def _read_header(path: Path, size: int = 512) -> bytes:
    """Read only the start of a file; wrappers can sit next to large binaries."""

    with path.open("rb") as stream:
        return stream.read(size)


def _is_runnable_file(path: Path, *, platform_name: str) -> bool:
    if not path.is_file():
        return False
    if platform_name == "nt":
        return True
    if not os.access(path, os.X_OK):
        return False
    try:
        first_line = _read_header(path).splitlines()[0].decode(
            "utf-8",
            errors="ignore",
        )
    except (IndexError, OSError):
        return True
    if not first_line.startswith("#!"):
        return True
    try:
        invocation = shlex.split(first_line[2:].strip())
    except ValueError:
        return False
    if not invocation:
        return False
    interpreter = Path(invocation[0])
    if interpreter.name == "env":
        commands = [part for part in invocation[1:] if not part.startswith("-")]
        return bool(commands and shutil.which(commands[0]))
    return interpreter.is_file()


def _castem_names(short: str, year: str, *, platform_name: str) -> tuple[str, ...]:
    stems = (f"castem{short}", f"castem{year}", "castem")
    if platform_name == "nt":
        return tuple(
            f"{stem}{suffix}"
            for stem in stems
            for suffix in (".bat", ".cmd", ".exe")
        )
    return stems


def _executable_from_directory(
    directory: Path,
    names: Sequence[str],
    *,
    platform_name: str,
) -> Path | None:
    for name in names:
        candidate = directory / name
        if _is_runnable_file(candidate, platform_name=platform_name):
            return candidate.resolve()
    return None


def resolve_castem_exe(
    version: str,
    *,
    platform_name: str | None = None,
    probe: bool = True,
) -> Path:
    """Resolve a Cast3M launcher without changing the historical version input.

    On Windows the launcher may be a Linux Cast3M inside WSL, reached through a
    generated ``castemNN-wsl.cmd`` wrapper (see :func:`wsl_castem_wrapper`):

    * ``CASTEM_PATH=wsl:/path/to/castem25`` (or ``wsl:<distro>:/path``) or
      ``CASTEM_BACKEND=wsl`` selects WSL explicitly;
    * ``CASTEM_BACKEND=native`` never uses WSL;
    * otherwise (``auto``) the native launcher is used when it exists and can
      run, and WSL when the native one is missing or cannot run (Windows Smart
      App Control can block the unsigned Cast3M executable). With
      ``probe=False`` the native launcher is not test-run; a verdict cached by
      an earlier probe is still used.
    """

    platform_name = os.name if platform_name is None else platform_name
    short, year = _castem_versions(version)
    if platform_name == "nt":
        selected = _select_windows_castem(short, year, probe=probe)
        if selected is not None:
            return selected
    return _resolve_native_castem(version, short, year, platform_name=platform_name)


def _resolve_native_castem(
    version: str, short: str, year: str, *, platform_name: str
) -> Path:
    names = _castem_names(short, year, platform_name=platform_name)
    configured = os.environ.get("CASTEM_PATH", "").strip()
    if configured:
        path = Path(configured).expanduser()
        candidate = (
            _executable_from_directory(path, names, platform_name=platform_name)
            if path.is_dir()
            else path.resolve()
            if _is_runnable_file(path, platform_name=platform_name)
            else None
        )
        if candidate is not None:
            return candidate
        raise FileNotFoundError(
            f"CASTEM_PATH does not identify a runnable Cast3M launcher: {path}"
        )

    for name in names:
        located = shutil.which(name)
        candidate = Path(located) if located else None
        if candidate is not None and _is_runnable_file(
            candidate,
            platform_name=platform_name,
        ):
            return candidate.resolve()

    candidates: list[Path] = []
    if platform_name == "nt":
        candidates.extend(
            Path(rf"C:\Cast3M\PCW_{short}\bin") / name
            for name in names
        )
    else:
        installation_roots = (
            Path("/u/logiciels/CASTEM"),
            Path("/opt/cast3m"),
            Path("/opt/CASTEM"),
            Path("/usr/local/cast3m"),
        )
        for root in installation_roots:
            candidates.extend(
                (
                    root / f"CASTEM{year}" / "bin" / f"castem{short}",
                    root / year / "bin" / f"castem{short}",
                    root / "bin" / f"castem{short}",
                )
            )

    for candidate in candidates:
        if _is_runnable_file(candidate, platform_name=platform_name):
            return candidate.resolve()

    expected = (
        f"castem{short}.bat or castem{short}.exe"
        if platform_name == "nt"
        else f"castem{short}"
    )
    wsl_hint = (
        f" On Windows, a Linux Cast3M installed inside WSL is also used "
        f"(CASTEM_PATH=wsl:/path/to/castem{short}); see docs/windows-wsl.md."
        if platform_name == "nt"
        else ""
    )
    raise FileNotFoundError(
        f"Cast3M {version} was not found. Set CASTEM_PATH to {expected} "
        "or its containing directory, or add the launcher to PATH." + wsl_hint
    )


# --------------------------------------------------------------------------- WSL bridge
#
# Windows Smart App Control can refuse to start the unsigned Windows Cast3M
# executable, and OpenFOAM has no native Windows build.  Both run unchanged in
# a Linux distribution under WSL 2.  The helpers below find WSL, translate
# paths and build Windows-side commands that run Linux programs in the
# Windows working folder (WSL mounts the Windows drives, so the files a Linux
# program writes appear in the same folder).

WSL_DISTRO_ENV = "DEM_WSL_DISTRO"
CASTEM_BACKEND_ENV = "CASTEM_BACKEND"
CASTEM_BACKENDS = ("auto", "native", "wsl")
WSL_WRAPPER_SUFFIX = "-wsl.cmd"
_IGNORED_DISTRIBUTIONS = ("docker-desktop", "docker-desktop-data")
_PROBE_FILE = "castem-probe.json"
_PROBE_TTL_SECONDS = {True: 30 * 86400.0, False: 86400.0}
_NO_WINDOW = getattr(subprocess, "CREATE_NO_WINDOW", 0)
_LAUNCHER_HELPER = "run-linux-launcher.sh"
_LAUNCHER_HELPER_TEXT = """\
#!/bin/sh
# Generated by DEM Crack Surface Mesher: run a Linux launcher from Windows.
# Usage: sh run-linux-launcher.sh /path/to/launcher [arguments...]
# The login profile is read so that a launcher that relies on PATH or on
# variables set there finds them, as it would in a terminal.
launcher="$1"
shift
if [ -r "$HOME/.profile" ]; then
    . "$HOME/.profile" >/dev/null 2>&1
fi
"$launcher" "$@"
"""
_FIND_LINUX_CASTEM = """\
short="$1"
year="$2"
for candidate in \\
    "$(command -v "castem$short" 2>/dev/null)" \\
    "$(command -v "castem$year" 2>/dev/null)" \\
    "$(command -v castem 2>/dev/null)" \\
    "$HOME/CASTEM$year/bin/castem$short" \\
    "$HOME/Cast3M/CASTEM$year/bin/castem$short" \\
    "/u/logiciels/CASTEM/CASTEM$year/bin/castem$short" \\
    "/opt/cast3m/CASTEM$year/bin/castem$short" \\
    "/opt/cast3m/$year/bin/castem$short" \\
    "/opt/cast3m/bin/castem$short" \\
    "/opt/CASTEM/CASTEM$year/bin/castem$short" \\
    "/opt/CASTEM$year/bin/castem$short" \\
    "/usr/local/cast3m/bin/castem$short"
do
    if [ -n "$candidate" ] && [ -f "$candidate" ] && [ -x "$candidate" ]; then
        printf '%s\\n' "$candidate"
        exit 0
    fi
done
exit 3
"""


def state_directory() -> Path:
    """Per-user folder for generated wrappers and cached probe results."""

    base = os.environ.get("LOCALAPPDATA") or tempfile.gettempdir()
    return Path(base) / "dem-crack-surface-mesher"


def wsl_executable() -> Path | None:
    """``wsl.exe`` on Windows, or ``None`` elsewhere or when WSL is absent."""

    if os.name != "nt":
        return None
    located = shutil.which("wsl.exe")
    if located:
        return Path(located)
    candidate = Path(os.environ.get("SystemRoot", r"C:\Windows")) / "System32" / "wsl.exe"
    return candidate if candidate.is_file() else None


def _decode_output(data: bytes | None) -> str:
    """Decode WSL output: its own messages may be UTF-16, Linux programs' UTF-8."""

    if not data:
        return ""
    if data.count(b"\x00") > len(data) // 4:
        return data.decode("utf-16-le", errors="replace").lstrip("\ufeff")
    return data.decode("utf-8", errors="replace")


def wsl_environment() -> dict[str, str]:
    """Environment for ``wsl.exe``: UTF-8 instead of UTF-16 for its own messages."""

    environment = dict(os.environ)
    environment["WSL_UTF8"] = "1"
    return environment


def wsl_command(
    arguments: Sequence[str | Path],
    *,
    distribution: str | None = None,
    cwd: Path | None = None,
) -> list[str]:
    """``wsl.exe [-d distribution] [--cd <Windows folder>] arguments``."""

    wsl = wsl_executable()
    if wsl is None:
        raise FileNotFoundError("WSL is not available on this machine (wsl.exe was not found).")
    command = [str(wsl)]
    if distribution:
        command += ["-d", distribution]
    if cwd is not None:
        command += ["--cd", str(Path(cwd).resolve())]
    return command + [str(argument) for argument in arguments]


def kill_process_tree(process: subprocess.Popen) -> None:
    """Stop a process and the processes it started.

    ``wsl.exe`` and the Cast3M launchers start child processes; killing only
    the first one leaves the others running.
    """

    if process.poll() is not None:
        return
    if os.name == "nt":
        try:
            subprocess.run(
                ["taskkill", "/F", "/T", "/PID", str(process.pid)],
                stdin=subprocess.DEVNULL,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
                timeout=30,
                check=False,
                creationflags=_NO_WINDOW,
            )
        except (OSError, subprocess.SubprocessError):
            pass
    if process.poll() is None:
        process.kill()
    try:
        process.wait(timeout=10)
    except subprocess.TimeoutExpired:
        pass


def run_captured(
    command: Sequence[str],
    *,
    cwd: Path | str | None = None,
    timeout: float,
    stdin_text: str | None = None,
    env: dict[str, str] | None = None,
) -> subprocess.CompletedProcess[bytes]:
    """``subprocess.run(capture_output=True, timeout=...)`` whose timeout always returns.

    The output goes to temporary files instead of pipes: with pipes, a child
    process that outlives the killed one keeps them open and the read after
    the timeout never ends.  Raises ``subprocess.TimeoutExpired``.
    """

    with (
        tempfile.TemporaryFile() as out,
        tempfile.TemporaryFile() as err,
        tempfile.TemporaryFile() as feed,
    ):
        if stdin_text is not None:
            feed.write(stdin_text.encode("utf-8"))
            feed.flush()
            feed.seek(0)
        process = subprocess.Popen(
            list(command),
            cwd=None if cwd is None else str(cwd),
            stdin=feed if stdin_text is not None else subprocess.DEVNULL,
            stdout=out,
            stderr=err,
            env=env,
            creationflags=_NO_WINDOW,
        )
        try:
            returncode = process.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            kill_process_tree(process)
            raise
        out.seek(0)
        err.seek(0)
        return subprocess.CompletedProcess(process.args, returncode, out.read(), err.read())


_SILENT_SECONDS = 120.0
_silent_until: dict[str, float] = {}


def run_wsl(
    arguments: Sequence[str | Path],
    *,
    distribution: str | None = None,
    cwd: Path | None = None,
    timeout: float = 60.0,
    stdin_text: str | None = None,
) -> subprocess.CompletedProcess[str]:
    """Run one WSL command and return its decoded output.

    Raises ``subprocess.TimeoutExpired`` when WSL does not answer in time, for
    example while a new distribution still waits for its first-run setup.  A
    distribution that did not answer is not asked again for
    ``_SILENT_SECONDS``: the call fails at once instead of waiting again.
    """

    command = wsl_command(arguments, distribution=distribution, cwd=cwd)
    if distribution and time.monotonic() < _silent_until.get(distribution, 0.0):
        raise subprocess.TimeoutExpired(command, timeout)
    try:
        completed = run_captured(
            command, timeout=timeout, stdin_text=stdin_text, env=wsl_environment()
        )
    except subprocess.TimeoutExpired:
        if distribution:
            _silent_until[distribution] = time.monotonic() + _SILENT_SECONDS
        raise
    return subprocess.CompletedProcess(
        completed.args,
        completed.returncode,
        _decode_output(completed.stdout),
        _decode_output(completed.stderr),
    )


@functools.lru_cache(maxsize=1)
def wsl_distributions() -> tuple[str, ...]:
    """Installed WSL distributions, the default first (Docker Desktop's are left out)."""

    if wsl_executable() is None:
        return ()
    try:
        completed = run_wsl(["--list", "--verbose"], timeout=20)
    except (OSError, subprocess.SubprocessError):
        return ()
    if completed.returncode != 0:
        return ()
    default: list[str] = []
    others: list[str] = []
    for line in completed.stdout.replace("\x00", "").splitlines()[1:]:
        text = line.strip()
        is_default = text.startswith("*")
        words = text.lstrip("*").split()
        if not words or words[0].lower() in _IGNORED_DISTRIBUTIONS:
            continue
        (default if is_default else others).append(words[0])
    return tuple(default + others)


def wsl_distribution() -> str | None:
    """The distribution to use: ``DEM_WSL_DISTRO``, else the default one."""

    configured = os.environ.get(WSL_DISTRO_ENV, "").strip()
    if configured:
        return configured
    names = wsl_distributions()
    return names[0] if names else None


def reset_wsl_cache() -> None:
    """Forget cached WSL lookups (after installing a distribution or a program)."""

    for cached in (wsl_distributions, _find_wsl_castem_cached):
        getattr(cached, "cache_clear", lambda: None)()
    _silent_until.clear()


def to_wsl_path(path: Path, distribution: str | None = None) -> str:
    """The Linux path under which WSL sees a Windows path."""

    resolved = str(Path(path).resolve())
    try:
        completed = run_wsl(
            ["--exec", "wslpath", "-a", resolved], distribution=distribution, timeout=30
        )
        lines = [line.strip() for line in completed.stdout.splitlines() if line.strip()]
        if completed.returncode == 0 and lines and lines[-1].startswith("/"):
            return lines[-1]
    except (OSError, subprocess.SubprocessError):
        pass
    drive, _, rest = resolved.partition(":")
    return f"/mnt/{drive.lower()}{rest.replace(chr(92), '/')}"


def find_wsl_castem(
    short: str, year: str, distribution: str | None = None
) -> tuple[str, str] | None:
    """``(distribution, Linux launcher path)`` of Cast3M inside WSL, or ``None``.

    A lookup that timed out (WSL busy, a distribution still in its first-run
    setup) is not remembered, so a later call tries again.
    """

    try:
        return _find_wsl_castem_cached(short, year, distribution or wsl_distribution())
    except subprocess.TimeoutExpired:
        return None


@functools.lru_cache(maxsize=8)
def _find_wsl_castem_cached(
    short: str, year: str, distribution: str | None
) -> tuple[str, str] | None:
    if not distribution:
        return None
    try:
        completed = run_wsl(
            ["--exec", "/bin/sh", "-l", "-s", "--", short, year],
            distribution=distribution,
            timeout=60,
            stdin_text=_FIND_LINUX_CASTEM,
        )
    except subprocess.TimeoutExpired:
        raise
    except (OSError, subprocess.SubprocessError):
        return None
    paths = [line.strip() for line in completed.stdout.splitlines() if line.strip().startswith("/")]
    if completed.returncode != 0 or not paths:
        return None
    return distribution, paths[-1]


def _write_if_changed(path: Path, text: str, *, newline: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    encoded = text.replace("\n", newline).encode("utf-8")
    if path.is_file() and path.read_bytes() == encoded:
        return
    path.write_bytes(encoded)


def wsl_castem_wrapper(short: str, distribution: str, linux_launcher: str) -> Path:
    """Write ``castemNN-wsl.cmd``: a Windows launcher for Linux Cast3M in WSL.

    It is called exactly like the native ``castemNN.bat`` (``cmd.exe /c
    <launcher> <deck>`` in the run folder), so every existing Cast3M workflow
    can use it unchanged.  The run folder becomes the Linux working directory.
    """

    wsl = wsl_executable()
    if wsl is None:
        raise FileNotFoundError("WSL is not available on this machine (wsl.exe was not found).")
    directory = state_directory()
    helper = directory / _LAUNCHER_HELPER
    _write_if_changed(helper, _LAUNCHER_HELPER_TEXT, newline="\n")
    helper_linux = to_wsl_path(helper, distribution)
    wrapper = directory / f"castem{short}{WSL_WRAPPER_SUFFIX}"
    text = (
        "@echo off\n"
        "rem Generated by DEM Crack Surface Mesher: Cast3M for Linux inside WSL.\n"
        f"rem wsl-distribution={distribution}\n"
        f"rem wsl-launcher={linux_launcher}\n"
        'set "WSL_UTF8=1"\n'
        f'"{wsl}" -d {distribution} --cd "%CD%" --exec /bin/sh "{helper_linux}" '
        f'"{linux_launcher}" %*\n'
        "exit /b %ERRORLEVEL%\n"
    )
    _write_if_changed(wrapper, text, newline="\r\n")
    return wrapper


def describe_castem_launcher(executable: Path | str) -> dict[str, str]:
    """Which Cast3M a launcher runs, for logs and run reports."""

    path = Path(executable)
    if path.name.lower().endswith(WSL_WRAPPER_SUFFIX):
        details = {"backend": "wsl", "launcher": str(path)}
        try:
            for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
                match = re.match(r"rem (wsl-distribution|wsl-launcher)=(.*)", line.strip())
                if match:
                    key = "distribution" if match.group(1) == "wsl-distribution" else "linux_launcher"
                    details[key] = match.group(2).strip()
        except OSError:
            pass
        return details
    return {"backend": "native", "launcher": str(path)}


def _probe_key(executable: Path) -> tuple[str, dict[str, float]] | None:
    try:
        stat = Path(executable).stat()
    except OSError:
        return None
    return str(Path(executable).resolve()).lower(), {
        "size": float(stat.st_size),
        "mtime": float(stat.st_mtime),
    }


def _load_probes() -> dict[str, dict[str, object]]:
    try:
        data = json.loads((state_directory() / _PROBE_FILE).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def cached_castem_verdict(executable: Path) -> bool | None:
    """Whether a recent probe found that this native launcher can run Cast3M."""

    key = _probe_key(executable)
    if key is None:
        return None
    entry = _load_probes().get(key[0])
    if not isinstance(entry, dict):
        return None
    if any(entry.get(name) != value for name, value in key[1].items()):
        return None
    runs = entry.get("runs")
    checked = entry.get("checked")
    if not isinstance(runs, bool) or not isinstance(checked, (int, float)):
        return None
    if time.time() - float(checked) > _PROBE_TTL_SECONDS[runs]:
        return None
    return runs


def _store_castem_verdict(executable: Path, runs: bool, detail: str) -> None:
    key = _probe_key(executable)
    if key is None:
        return
    probes = _load_probes()
    probes[key[0]] = {**key[1], "runs": runs, "checked": time.time(), "detail": detail[-400:]}
    try:
        _write_if_changed(
            state_directory() / _PROBE_FILE, json.dumps(probes, indent=2) + "\n", newline="\n"
        )
    except OSError:
        pass


def probe_castem(executable: Path, *, timeout: float = 180.0) -> tuple[bool, str]:
    """Run a one-line deck; ``(True, output)`` only if Cast3M really ran it.

    A launcher can exist and still fail to start the solver, for example when
    Windows Smart App Control blocks the unsigned Cast3M executable.  The
    verdict is cached per launcher (by size and modification time).
    """

    with tempfile.TemporaryDirectory(prefix="castem-probe-", ignore_cleanup_errors=True) as folder:
        deck = Path(folder) / "probe.dgibi"
        deck.write_bytes(b"MESS 'PROBE_OK';\nFIN;\n")
        try:
            completed = run_captured(
                castem_command(Path(executable), Path(deck.name)), cwd=folder, timeout=timeout
            )
            output = _decode_output(completed.stdout) + _decode_output(completed.stderr)
        except (OSError, subprocess.SubprocessError) as exc:
            output = f"{type(exc).__name__}: {exc}"
    runs = probe_succeeded(output)
    _store_castem_verdict(Path(executable), runs, output)
    return runs, output


def probe_succeeded(output: str) -> bool:
    """Cast3M printed the probe message, not only an echo of the deck line."""

    return any("PROBE_OK" in line and "MESS" not in line for line in output.splitlines())


def _parse_wsl_spec(spec: str) -> tuple[str | None, str]:
    """``/path`` or ``<distribution>:/path`` from ``CASTEM_PATH=wsl:...``."""

    spec = spec.strip()
    if spec.startswith("/"):
        return None, spec
    distribution, separator, path = spec.partition(":")
    if not separator or not path.startswith("/") or not distribution:
        raise ValueError(
            "CASTEM_PATH=wsl:... must name a Linux path, for example "
            "wsl:/opt/cast3m/bin/castem25 or wsl:Ubuntu:/opt/cast3m/bin/castem25."
        )
    return distribution, path


def _select_windows_castem(short: str, year: str, *, probe: bool) -> Path | None:
    """The WSL wrapper when WSL should run Cast3M; ``None`` for the native rules."""

    configured = os.environ.get("CASTEM_PATH", "").strip()
    backend = os.environ.get(CASTEM_BACKEND_ENV, "").strip().lower() or "auto"
    if backend not in CASTEM_BACKENDS:
        raise ValueError(f"{CASTEM_BACKEND_ENV} must be one of {', '.join(CASTEM_BACKENDS)}.")
    if configured.lower().startswith("wsl:"):
        distribution, linux_path = _parse_wsl_spec(configured[4:])
        distribution = distribution or wsl_distribution()
        if not distribution:
            raise FileNotFoundError(
                "CASTEM_PATH selects WSL, but no WSL distribution is installed "
                "(install one with: wsl --install -d Ubuntu)."
            )
        return wsl_castem_wrapper(short, distribution, linux_path)
    if backend == "native" or configured:
        return None
    if backend == "wsl":
        found = find_wsl_castem(short, year)
        if found is None:
            raise FileNotFoundError(
                f"{CASTEM_BACKEND_ENV}=wsl, but no Linux Cast3M {short} was found in WSL "
                f"({wsl_distribution() or 'no distribution installed'}). Install it there, or "
                f"set CASTEM_PATH=wsl:/path/to/castem{short}."
            )
        return wsl_castem_wrapper(short, *found)

    try:
        native = _resolve_native_castem(year, short, year, platform_name="nt")
    except FileNotFoundError:
        native = None
    if native is not None:
        verdict = cached_castem_verdict(native)
        if verdict is True or (verdict is None and not probe):
            return native
    found = find_wsl_castem(short, year)
    if found is None:
        return native
    if native is not None and cached_castem_verdict(native) is None:
        runs, _output = probe_castem(native)
        if runs:
            return native
    return wsl_castem_wrapper(short, *found)


def _fallback_shell(path: Path) -> str | None:
    """Return an interpreter for an executable text wrapper with no valid shebang."""

    try:
        header = _read_header(path)
    except OSError:
        return None
    if not header or header.startswith(b"#!") or b"\0" in header:
        return None
    first_line = header.splitlines()[0].decode("utf-8", errors="ignore").strip()
    declared = re.fullmatch(r"#\s*(/\S+)(?:\s+.*)?", first_line)
    if declared and Path(declared.group(1)).is_file():
        return declared.group(1)
    return "/bin/sh"


def castem_command(
    executable: Path,
    dgibi: Path,
    *,
    platform_name: str | None = None,
) -> list[str]:
    """Build the native command for one Cast3M DGIBI run."""

    platform_name = os.name if platform_name is None else platform_name
    executable = Path(executable)
    dgibi = Path(dgibi)
    if platform_name == "nt":
        return ["cmd.exe", "/c", str(executable), str(dgibi)]
    fallback_shell = _fallback_shell(executable)
    prefix = [fallback_shell, str(executable)] if fallback_shell else [str(executable)]
    return [*prefix, dgibi.name]


def adapt_legacy_castem_command(
    command: Sequence[str],
    *,
    platform_name: str | None = None,
) -> list[str]:
    """Translate the Cast3M workflow's ``cmd.exe /c`` form on non-Windows hosts."""

    platform_name = os.name if platform_name is None else platform_name
    normalized = [str(part) for part in command]
    if (
        platform_name != "nt"
        and len(normalized) >= 4
        and Path(normalized[0]).name.lower() == "cmd.exe"
        and normalized[1].lower() == "/c"
    ):
        return castem_command(
            Path(normalized[2]),
            Path(normalized[3]),
            platform_name=platform_name,
        )
    return normalized


def resolve_gmsh_exe(*, platform_name: str | None = None) -> Path:
    """Resolve Gmsh from an override, PATH, or common native locations."""

    platform_name = os.name if platform_name is None else platform_name
    names = ("gmsh.exe", "gmsh") if platform_name == "nt" else ("gmsh", "gmsh.exe")
    configured = os.environ.get("GMSH_PATH", "").strip()
    if configured:
        path = Path(configured).expanduser()
        candidate = (
            _executable_from_directory(path, names, platform_name=platform_name)
            if path.is_dir()
            else path.resolve()
            if _is_runnable_file(path, platform_name=platform_name)
            else None
        )
        if candidate is not None:
            return candidate
        raise FileNotFoundError(
            f"GMSH_PATH does not identify a runnable Gmsh executable: {path}"
        )

    for name in names:
        located = shutil.which(name)
        candidate = Path(located) if located else None
        if candidate is not None and _is_runnable_file(
            candidate,
            platform_name=platform_name,
        ):
            return candidate.resolve()

    if platform_name == "nt":
        candidates = (
            Path(r"C:\Program Files\Gmsh\gmsh.exe"),
            Path(r"C:\Program Files (x86)\Gmsh\gmsh.exe"),
        )
    else:
        candidates = (
            Path("/usr/bin/gmsh"),
            Path("/usr/local/bin/gmsh"),
            Path.home() / ".local" / "bin" / "gmsh",
            Path("/Applications/Gmsh.app/Contents/MacOS/gmsh"),
        )
    for candidate in candidates:
        if _is_runnable_file(candidate, platform_name=platform_name):
            return candidate.resolve()
    raise FileNotFoundError(
        "Gmsh was not found. Set GMSH_PATH to the executable or its directory, "
        "or add gmsh to PATH."
    )


def launch_gmsh(mesh: Path, *, cwd: Path | None = None) -> subprocess.Popen[str]:
    """Open an existing mesh with the native Gmsh executable."""

    executable = resolve_gmsh_exe()
    mesh = Path(mesh).resolve()
    if not mesh.is_file():
        raise FileNotFoundError(f"Mesh does not exist: {mesh}")
    return subprocess.Popen(
        [str(executable), str(mesh)],
        cwd=str(cwd or mesh.parent),
        text=True,
    )


def open_with_default_application(path: Path) -> subprocess.Popen[str] | None:
    """Open a file or directory with the platform's desktop application."""

    target = Path(path).expanduser().resolve()
    if not target.exists():
        raise FileNotFoundError(f"Path does not exist: {target}")
    if os.name == "nt":
        os.startfile(str(target))  # type: ignore[attr-defined]
        return None
    if sys.platform == "darwin":
        command = ["open", str(target)]
    else:
        opener = shutil.which("xdg-open")
        command = [opener, str(target)] if opener else []
        if not command:
            gio = shutil.which("gio")
            command = [gio, "open", str(target)] if gio else []
        if not command:
            raise FileNotFoundError(
                "No desktop opener was found. Install xdg-utils or use gio."
            )
    return subprocess.Popen(command, text=True)


def h5py_problem() -> str | None:
    """Why h5py cannot be imported, with the fix; ``None`` when it works.

    The Cast3M workflow module reports any h5py import failure as "h5py is not
    installed", which is misleading when Windows refused to load its DLLs.
    """

    try:
        import h5py  # noqa: F401
    except Exception as exc:  # noqa: BLE001 - any import failure is reported
        message = f"h5py cannot be imported ({type(exc).__name__}: {exc})."
        if os.name == "nt" and "DLL load failed" in str(exc):
            message += (
                " Windows refused to load its native modules (Smart App Control can block "
                "the unsigned PyPI wheels). Use the signed Conda packages instead: "
                "conda env create -f environment-windows.yml, then run the tool from "
                "the dem-crack-mesher environment."
            )
        else:
            message += " Install the requirements: python -m pip install -r requirements.txt."
        return message + " DEAP fitting, LCL results and FISS post-processing need h5py."
    return None


def install_legacy_resolvers(module: ModuleType) -> None:
    """Route the Cast3M workflow's resolver calls through the portable implementations."""

    module.resolve_castem_exe = resolve_castem_exe
    module.resolve_gmsh_exe = resolve_gmsh_exe
