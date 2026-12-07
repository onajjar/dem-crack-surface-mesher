# Scripts

Run them from the repository root with the project's Python, for example
`python scripts/verify_baseline.py`. Scripts that take options print them with
`--help`; the figure scripts marked *runs at once* have no options and start
working (and overwrite images) as soon as they are called.

## Setup

| Script | Purpose |
|---|---|
| `setup_windows.ps1` | Create `.venv` and install the pinned requirements on Windows |
| `setup_linux.sh` | The same on Linux (`--check-only` only reports the Python it would use) |
| `run_linux.sh` | Start `dem_crack_mesher.py` with the Linux `.venv`; same arguments |

## Checks

| Script | Purpose |
|---|---|
| `verify_baseline.py` | Protected files against `BASELINE_SHA256SUMS` (CI, Docker build) |
| `validate_matlab_fitting.py` | Python fitting against the frozen MATLAB R2025b arrays (CI) |
| `validate_deap_examples.py` | Python DEAP fitting against the four archived MATLAB surfaces |
| `verify_shape_interfaces.py` | Hole-wall counts and seams in a final BDF |
| `validate_python_only_mesh.py` | Python-only mesh against a Cast3M reference mesh |

## Examples and benchmarks (need Cast3M)

| Script | Purpose |
|---|---|
| `run_multiple_holes_example.py` | The two-hole example through the unchanged T13 GUI code |
| `run_python_holes_example.py` | The same example through the Python hole-fill path |
| `benchmark_hole_optimization.py` | Baseline versus Python hole fills, timed |

## Figures (rewrite files in `docs/assets/`)

| Script | Purpose |
|---|---|
| `render_workflow.py` | `docs/workflow.puml` to `workflow.png` (needs PlantUML) |
| `render_mesh.py` | Mesh preview from a real Cast3M BDF |
| `render_hole_mesh_comparison.py` | Reference versus scientific hole meshes |
| `render_surface_sources.py` | Documented generated surfaces (*runs at once*) |
| `capture_scientific_ui.py` | Workbench screenshots and GIF (*runs at once*, Windows desktop) |
| `capture_demo.py` | Same as `capture_scientific_ui.py` (*runs at once*) |
| `capture_characterization_ui.py` | Characterization tab screenshots (*runs at once*) |

## MATLAB

| Script | Purpose |
|---|---|
| `generate_matlab_reference.m` | Regenerate the frozen MATLAB reference arrays with the legacy code |
