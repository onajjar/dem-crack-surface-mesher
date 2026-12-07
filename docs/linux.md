# Linux installation and execution

The maintained Scientific Workbench and headless runner support Linux without
modifying the immutable Cast3M workflow (formerly T13) source. A small platform adapter
discovers and starts the native Cast3M and Gmsh executables, translates the
legacy `cmd.exe /c` form used by preserved FISS code, and opens files or
directories with `xdg-open`/`gio`.

## Install

From the repository root:

```bash
./scripts/setup_linux.sh
```

The script resolves the repository from its own location, so it can also be
called from another working directory. It uses `PYTHON_BIN` when set,
otherwise tries `python3.13` to `python3.10`, `python3`, `python` and a Python
installed with uv; Python 3.10 to 3.13 is required, because the pinned
packages have ready-made builds only up to 3.13 (a newer Python would compile
SciPy from source, which fails without OpenBLAS). If your `python3` is newer
(Ubuntu 26.04 ships 3.14), run `uv python install 3.13` and the setup again.
It creates or reuses `.venv` (rebuilding one made with an unsupported Python),
installs `requirements.txt` with the recorded versions in
`constraints-baseline.txt`, checks the imports, and only then marks the setup
as finished: `scripts/run_linux.sh` refuses to start after a failed setup. To check discovery without creating or
modifying an environment, run:

```bash
./scripts/setup_linux.sh --check-only
```

If Conda is active and you specifically want its interpreter to create
`.venv`, use:

```bash
PYTHON_BIN=python ./scripts/setup_linux.sh
```

Alternatively, install directly in a dedicated Conda environment:

```bash
conda create -n dem-crack-mesher python=3.11
conda activate dem-crack-mesher
python -m pip install --upgrade pip
python -m pip install -r requirements.txt -c constraints-baseline.txt
```

On Debian or Ubuntu, install Tk first if the GUI package is absent:

```bash
sudo apt install python3-venv python3-tk
```

Cast3M and Gmsh remain external applications. They are never downloaded by the
project. Make their launchers discoverable on `PATH`, or set explicit paths:

```bash
export CASTEM_PATH=/path/to/castem25
export GMSH_PATH=/path/to/gmsh
```

`CASTEM_PATH` and `GMSH_PATH` may also name directories containing those
executables. The Cast3M version field accepts both `25` and `2025`.

## Run

Launch the desktop workbench:

```bash
./scripts/run_linux.sh
```

`scripts/run_linux.sh` runs `dem_crack_mesher.py` with the `.venv` Python and
takes the same arguments; with another environment active (Conda, for
example), `python3 dem_crack_mesher.py` is equivalent. `--help` lists the other
commands (LCL flow, OpenFOAM export and runs, DEAP fitting).

Validate a complete INI configuration without starting Cast3M:

```bash
./scripts/run_linux.sh --headless examples/scientific-run.ini --validate-only
```

Run the same two-hole conversion through the native Cast3M launcher:

```bash
./scripts/run_linux.sh --headless examples/scientific-run.ini
```

The configured working directory receives the canonical CSV copies, generated
DGIBI, Cast3M console log, separate volume/boundary BDFs, merged CFD-facing
BDF, and `headless-run-report.json`. `success: true`, return code zero, an
empty `missing_outputs` list, and a nonempty final BDF are the minimum
completion checks. During the merge, line- or point-collapsed `CQUAD4` records
at exactly closed crack fronts are omitted from the combined BDF. These shells
have zero physical area; the Cast3M volume, fitted faces, and separate raw BDFs
remain unchanged.

Run the bundled raw-DEAP example directly:

```bash
./scripts/run_linux.sh --headless examples/deap/1_simple/run.ini --surface-mode deap
gmsh examples/deap/1_simple/results/combined_ti10_crpa1_smfa60_numsp20_opmin10.bdf \
  -check -nopopup
```

The Python mesher (the reference) needs no Cast3M, so it runs when Cast3M is not installed:

```bash
./scripts/run_linux.sh --headless examples/python-only-chambers/run.ini
```

## OpenFOAM

Exported OpenFOAM cases run natively: install OpenFOAM.org or OpenFOAM.com,
then use **Run case in OpenFOAM** on the Mesh tab, `run_openfoam = true` in an
INI file, or:

```bash
./scripts/run_linux.sh openfoam-run --check
./scripts/run_linux.sh openfoam-run path/to/openfoam_case
```

See the [OpenFOAM export guide](openfoam-export.md). Windows reaches the same
installations through WSL ([Windows and WSL guide](windows-wsl.md)).

## Verified Linux runs

The port was exercised on 2026-07-29 (before the code moved into the
`dem_crack_mesher/` package) with Python 3.13, Cast3M 2025.0, and Gmsh 4.13.1:

| Input | Result |
|---|---|
| Raw `examples/deap/1_simple` HDF5 | Cast3M return code `0`, error level `0`, no missing output, maximum fitted/reference error `1.67e-15 m` |
| Raw-DEAP combined BDF | 2,399 `GRID`, 722 `CHEXA`, 798 non-zero `CQUAD4`, 6 `PSHELL`; Gmsh `-check` return code `0` |
| Bundled 50 × 50 CSV with two circular holes | Cast3M return code `0`, no missing output, 64 matching interface edges per hole |
| Two-hole combined BDF | 39,990 `GRID`, 19,480 `CHEXA`, 20,520 `CQUAD4`, 8 `PSHELL`; Gmsh `-check` return code `0` |

The two-hole rows were produced by the former bulk-holes mode (Cast3M volume
with Python hole fills), which has since been removed. They are kept as a dated record.

## Diagnostics

Confirm launcher discovery:

```bash
command -v castem25
command -v gmsh
.venv/bin/python - <<'PY'
from dem_crack_mesher.runtime.platform_runtime import resolve_castem_exe, resolve_gmsh_exe

print(resolve_castem_exe("25"))
print(resolve_gmsh_exe())
PY
```

Run the complete source and portability checks:

```bash
.venv/bin/python -m pip install --no-user \
  -r requirements-dev.txt -c constraints-baseline.txt
MPLCONFIGDIR=/tmp/dem-cfd-crack-matplotlib \
  .venv/bin/python -m pytest -q
MPLCONFIGDIR=/tmp/dem-cfd-crack-matplotlib \
  .venv/bin/python -m pytest -q -m castem    # only the tests that run Cast3M
.venv/bin/python -m ruff check .
.venv/bin/python scripts/verify_baseline.py
```

On a remote machine without an X display, use `--headless`. If a virtual X
server is installed, `xvfb-run -a ./scripts/run_linux.sh` can be used for a GUI startup
smoke test.
