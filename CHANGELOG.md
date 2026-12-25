# Changelog

All notable repository-level changes are documented here. This project follows the structure of [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) without claiming semantic-versioning compatibility for the preserved computational code.

## [Unreleased]

### Changed

- The setup scripts accept Python 3.10 to 3.13 only, the versions for which
  the pinned packages have ready-made builds and that CI tests. A newer
  Python (for example 3.14 or 3.15) is refused with instructions instead of
  failing while compiling SciPy. `scripts/setup_linux.sh` prefers
  `python3.13` to `python3.10` and finds a Python installed with uv, rebuilds
  a `.venv` made with an unsupported Python (as does
  `scripts/setup_windows.ps1`, which also tries `py -3.13` to `py -3.10`), and
  checks the imports; `scripts/run_linux.sh` refuses to start until a setup
  has finished.
- One Python mesher, and it is the reference. The Python HEXA8 mesher
  (`mode = python_only`, Workbench label "Python mesher (reference) — no DGIBI,
  Cast3M, or Gmsh") is now the default in the Workbench, the headless runner and
  the examples. The second Python mesher, the bulk-holes mode (`mode = python`:
  Python hole fills loaded by Cast3M with `LIRE 'NAS'`), is removed together
  with `scripts/run_python_holes_example.py`,
  `scripts/benchmark_hole_optimization.py`,
  `scripts/render_hole_mesh_comparison.py`, `docs/python-hole-interpolation.md`,
  `docs/provisional-verification.md` and the Workbench "Open mesh comparison"
  button. An old INI file with `mode = python` still loads: it runs the Python
  mesher and prints a note. The former T13 program is renamed the Cast3M
  workflow: `dem_crack_mesher/baseline/castem_pipeline_gui_t13.py` is now
  `dem_crack_mesher/castem/castem_workflow.py` (bytes unchanged, still in
  `BASELINE_SHA256SUMS`), the INI mode is `castem` and the command is
  `castem-gui`. The old names `reference`, `baseline` and `baseline-gui` are
  still accepted. The two DEAP examples whose crack walls touch
  (`examples/deap/1_simple` and `examples/deap/4_brazilian`) use
  `mode = castem`. Modules: `python_hole_interpolation.py` is now
  `mesh/geometry.py`, and `castem_pipeline_gui_python_holes.py` is now
  `app/castem_mesh_run.py`.
- One code line for Windows and Linux. The `main`, `windows` and `linux`
  branches now hold the same version; the former `linux` branch's setup
  (`scripts/setup_linux.sh`, `scripts/run_linux.sh`, which starts
  `dem_crack_mesher.py` with the Linux `.venv`), its guide (`docs/linux.md`) and
  its test join the Windows setup and the WSL support. README, installation and
  troubleshooting cover both systems. Tests that start Cast3M carry the
  `castem` marker (`pytest -m castem` runs only them, `-m "not castem"` skips
  them).
- Clearer folders: `docs/` and `scripts/` have index READMEs; the
  characterization documents use the same lower-case names as the other guides
  (`characterization.md`, `characterization-equations.md`,
  `characterization-implementation-report.md`, `synthetic-crack-generation.md`);
  `validation/validate_python_only_mesh.py` moved to `scripts/`.
- One entry point and a package by topic. The repository folder now holds one
  Python file, `dem_crack_mesher.py`: without arguments it opens the
  Scientific Workbench, `--headless CONFIG` runs an INI file as before, and
  `--help` lists the other commands (`headless`, `lcl-results`, `lcl-flow`,
  `lcl-castem-deck`, `openfoam-export`, `openfoam-run`, `deap-fit`,
  `baseline-gui`). The modules moved to `dem_crack_mesher/`, changed only in
  their imports, the paths that depend on their location (the Workbench's
  repository folder and icon, the characterization equations report) and the
  commands quoted in usage texts: `app/` (`castem_pipeline_gui_scientific`,
  `castem_pipeline_headless`, `castem_pipeline_gui_python_holes`,
  `characterization_gui`, `lcl_gui`), `surface/` (`deap_crack_surface`,
  `matlab_floating_point`, `matlab_lapack`, `surface_generation`,
  `dataset_naming`), `mesh/` (`python_volume_mesher`,
  `python_hole_interpolation`, `chamber_geometry`, `mesh_frame`, `stl_export`,
  `bdf_compat`), `flow/` (`lcl_flow`, `lcl_postprocess`, `lcl_castem`,
  `openfoam_export`, `openfoam_runner`), `runtime/` (`platform_runtime`),
  `characterization/` (was `crack_characterization/`) and `baseline/`
  (`castem_pipeline_gui_t13.py`, `bpm_cfx.ico`). The protected baseline files
  and the three fitting-provenance files keep their bytes and hashes; only
  their paths changed in `BASELINE_SHA256SUMS` and `.gitattributes`. Old
  commands such as `python castem_pipeline_gui_scientific.py` become
  `python dem_crack_mesher.py`; the Docker entry point changed accordingly.

### Added

- `crack-leak`: one command from a DEAP results folder (raw broken faces, with
  branches) or the four surface CSV files to the air leak, at low pressure and at
  several bar: mass flow, Mach and Reynolds numbers, choking, and the pressure and
  mass flux of every face. Round holes can be closed or at a pressure.
  `--repair-sealed-edges` reopens edge lines closed by the surface fit; it is off by
  default. `--solver auto` resolves a single sheet across the gap (`crack_gap3d`) and
  averages over the gap elsewhere (`crack_network_flow`); the output names the solver.
  Both find choking at the outlet and inside the crack and include the pressure loss at
  folds (`--no-bend-losses` leaves it out).
  On the fitted `4_brazilian` at 4 bar over, the first is within 0.8 % of fine 3D OpenFOAM
  results, the second 2.4 % off (goal 2 %). See
  `docs/crack-leak.md`. Existing commands keep their defaults and results.

- Windows runs through WSL 2 (`docs/windows-wsl.md`). Exported OpenFOAM cases
  run from the tool (`openfoam_runner.py`, **Run case in OpenFOAM** on the Mesh
  tab, headless `[mesh] run_openfoam = true`) with OpenFOAM installed in a WSL
  distribution, or natively on Linux; the report holds the completion, final
  time and `flowRate_<patch>` values. A Linux Cast3M in WSL replaces a Windows
  launcher that cannot run: `CASTEM_PATH=wsl:/path/castemNN`, or automatic
  discovery with `CASTEM_BACKEND=auto|native|wsl`; the Windows launcher is
  probed once with a one-line deck and the verdict cached. Without a
  distribution the previous behaviour is unchanged.
- The Scientific Workbench reports at start-up why h5py cannot be imported
  (the baseline module only says "h5py is not installed").

- Local cubic law (LCL) flow inside the tool (`lcl_flow.py`,
  `lcl_postprocess.py`, `lcl_gui.py`): a new **LCL flow** tab, the headless
  `operation = lcl` and `[lcl]` section, and a command line. It solves
  `div(K grad P^2) = 0` (ideal gas) or `div(K grad P) = 0` (incompressible) on
  the surface grid with bilinear finite elements, on the inclined mid-surface
  (`K = e^3/12 sqrt(det G) G^-1`) or the projected plane, with the wall-normal
  or vertical opening, contact handling, in-plane refinement and a grid
  convergence report. A modification factor `eta` scales `K`: a constant, an
  expression of the local opening, a table, or separate `eta_x` and `eta_y`.
  **Post-process results** shows the pressure, temperature and velocity fields
  (maps with streamlines, 3D mid-surface), profiles along the flow and the flow
  curve; results are written as HDF5, JSON, CSV and PNG. An optional thermal
  entry model handles a gas entering at another temperature. With
  `backend = castem` the same problem is solved by Cast3M when it is installed
  (`lcl_castem.py`), and checked against the built-in solver. See
  `docs/lcl-flow.md` and `examples/lcl/`.

- Mesh outputs in the original DEAP axes (`mesh_frame.py`, default
  `[mesh] output_frame = deap`, Scientific Workbench "Mesh coordinates"). The
  fit reorients the crack to plane `x-y` and opening `z`; the delivered BDF,
  STL, MED and OpenFOAM points now undo that axis permutation (fit orientation
  from `[mesh] output_orientation`, else `[surface] orientation`, else `ZX`).
  BDF coordinates are permuted textually, exactly, and tagged with a frame
  comment that `openfoam_export.py` reads back (`--output-frame`).
  `output_frame = fitted` keeps the previous behaviour. See
  `docs/mesh-coordinate-frame.md`.

- Added an OpenFOAM case export (`openfoam_export.py`) for every mesh backend,
  available in the Scientific Workbench, in the headless runner
  (`[mesh] export_openfoam` and `[openfoam]`) and as a command-line tool for an
  existing run directory or merged BDF. It writes an ASCII or binary polyMesh
  with named crack, hole and chamber patches, chamber cell zones (rebuilt from
  the crack mouths for a merged BDF) and oriented crack-mouth face zones, and a
  laminar `simpleFoam` or `rhoSimpleFoam` case for OpenFOAM.com or `foamRun`
  case for OpenFOAM.org, with flow-rate monitors, `Allrun`/`Allclean`, a length
  scale and an OpenFOAM-style quality report. The pressure equation interpolates
  its coefficient harmonically, so the case stays stable where thin crack layers
  meet much thicker chamber cells. Warped thin
  hexahedra that would fail the face-pyramid check are split into prisms column
  by column, only where needed; coincident Cast3M nodes are merged and
  degenerate cells on closed contacts are collapsed or dropped. A previous
  export is archived, never deleted. See `docs/openfoam-export.md`.
- Added an MIT `LICENSE`; `source_codes/fiss.eso` keeps its original Cast3M terms.
- Added 216 frozen MATLAB reference cases and native Windows/Linux numerical CI.
- Published the September 2026 review, comparison figures and reproducible evidence
  under `docs/validation/matlab-parity-2026-09-06/`.
- Added a reproducible Linux-container workflow for Windows Docker Desktop and
  Linux Docker Engine, including Compose, persistent example output, beginner
  diagrams, host-Python-free validation/meshing commands, and CI smoke tests.
- Added a repository-relative Windows setup script that discovers Conda,
  standard Python, or the optional `py` launcher and rejects unsupported Python
  versions before creating `.venv`; documented both virtualenv and Conda setup.
- Added Vassaux et al. (2016) as the methodological reference for the
  beam-particle/discrete-element model underlying the DEM microcracking data.
- Added and fully meshed the source-free `fractal-advanced.ini` example; its
  13,870 HEXA8 cells passed all Gauss-point checks with minimum scaled Jacobian
  `0.580399`, and an independent topology audit found 110,960 positive corner
  Jacobians with no residual hole-fill seams.
- Added centralized pytest/Ruff configuration, CI linting, public contribution templates, and broader generated-file exclusions for release readiness.
- Added CSV, reproducible self-affine fractal, and constant-plane surface sources behind one canonical four-grid Cast3M contract.
- Added publisher-verified article citation guidance, GitHub-native
  `CITATION.cff` metadata, and a reusable BibTeX record for the scientific
  crack-reconstruction methodology.
- Added a one-click Scientific Workbench DEAP fitting example backed by the
  bundled `1_simple` raw-HDF5 application and its validated fit configuration.
- Added a compact, clickable publisher DOI citation below the Scientific
  Workbench so the methodological reference remains visible without competing
  with the meshing controls.
- Added an optional Python-only advanced crack-characterization stage operating
  on the shared reconstructed `SurfaceGrid`, with global-Z/local-normal
  aperture, robust statistics, directional geometrical tortuosity, cubic-law
  flow-path proxies, roughness/Hurst diagnostics, orientation/connectivity,
  anisotropic synthetic generation, publication figures, and complete exports.
- Added a versioned physical-equations report covering every implemented
  characteristic, estimator, unit, assumption, reliability rule, synthetic
  equation, and output mapping. Each characterization run copies the report to
  its working-directory results as `characterization_equations.md`.
- Added automatic reconstruction-preserving 2D wavelet decomposition for both
  crack walls, the mid-surface, and both aperture definitions. Full-resolution
  coarse and dyadic horizontal/vertical/diagonal detail surfaces, wavelength
  metadata, figures, and reconstruction errors are isolated under
  `wavelet_decomposition/`.
- Added three documented synthetic presets, an all-options ensemble example,
  and bounded plotting bins that prevent pathological memory use for nearly
  discrete bottleneck distributions. Constant and numerically degenerate
  aperture distributions are rendered as single-value markers, avoiding
  NumPy divide-by-zero warnings from zero-width density bins.
- Added a dedicated non-blocking Workbench tab, characterize-only and
  characterize-then-mesh headless operations, five validated examples,
  independent MATLAB analytical reference data, and a documented legacy
  algorithm/cleanup audit.
- A single scientific launcher with preflight validation, XY geometry preview, reference/bulk solver modes, streamed status, and separated mesh/FISS workflows.
- Vectorized rectilinear interpolation and complete lower/upper/mean NASTRAN hole-fill meshes imported by Cast3M with `LIRE 'NAS'`.
- Explicit geometric hole inflation controlled by `num_el_fill` and `re_fact_hole`, plus topology and orientation checks.
- A reproducible Cast3M comparison benchmark, focused tests, provisional verification report, and real BDF-based mesh comparison assets.
- A compatibility redirect from the earlier Python-hole launcher to the scientific workbench.
- Mode-aware preflight, complete documented-example loading, dirty-state tracking, mutually exclusive mesh/FISS runs, stale-output archival, and fresh-output manifest verification.
- Conformal hole-fill angular subdivision that matches each surrounding `nelem_x`/`nelem_y` edge count and removes the 1-to-2 hanging-node interface.
- A one-click scientific-workbench action for opening the generated combined or volume BDF in Gmsh.
- A no-interface INI runner covering mesh, multiple holes, exports, merge/Gmsh controls, and optional FISS execution.
- Generalized conformal holes for circles, rotated rectangles, equilateral triangles, and regular polygons, with shape-dependent GUI/INI parameters and a real four-shape Cast3M example.
- Added dynamic surface-source controls, Hurst/fractal-dimension parameterization, deterministic seeds, RMS roughness/aperture controls, constant-Z examples, real Cast3M executions, and BDF topology/Jacobian verification.
- Integrated raw DEAP HDF5 fitting into the GUI and headless runner, including
  per-run `--surface-mode`, four MATLAB-reference validations at `1e-12 m`, Git
  LFS routing for large example inputs, and comparison/report artifacts.

### Changed

- The workflow figure in the README is drawn with PlantUML from `docs/workflow.puml` and now shows the LCL flow branch; `scripts/render_workflow.py` rebuilds it. The Mermaid source `docs/workflow.mmd` is removed.
- Made source-free Python-only HEXA8 the Workbench default and disabled the
  Cast3M DGIBI path/browser, launcher version, and Gmsh controls until a Cast3M
  backend is selected.
- Extended meshing-time fractal synthesis with directional Hurst exponents,
  paired X/Y roll-off wavelengths, Gaussian/uniform/Laplace/lognormal
  marginals, separate lower/upper wall RMS targets, configurable wall
  correlation, independent opposing walls, variable aperture, and positive
  minimum-aperture enforcement with target-versus-achieved reporting.
- Refreshed the current Workbench stills, characterization stills, generated
  surface comparison, workflow diagram, and animated walkthrough; the demo now
  includes the embedded Characterization tab.
- Integrated the complete inlet/outlet chamber construction and conditional
  BDF exports directly into the single `source_codes/castem_tool.dgibi` mesh
  source behind the native `opti_chamb = 0/1` option.
- Reduced Python chamber handling to validation and scalar parameter patching;
  Python no longer stores or injects Cast3M chamber geometry.
- Retained the embedded chamber preset, complete `[chambers]` example,
  parameter/output reporting, named BDF/STL boundaries, and bulk Python hole
  path while removing the redundant chamber template and example DGIBI.
- Made `castem_pipeline_gui_scientific.py` the single primary GUI/headless launcher via `--headless CONFIG`, while retaining the standalone headless command for compatibility.
- Removed a dead scientific-UI assignment without changing runtime behavior.
- Replaced the legacy T13 interface GIF with the current multi-tab Scientific
  Workbench walkthrough and removed the obsolete baseline screenshot.
- Replaced the MATLAB runtime dependency for DEAP crack fitting with a Python
  quadratic LOESS implementation, explicit DEAP-fit/CSV-bypass controls, four
  application datasets, fit reports, and archived MATLAB provenance sources.
- Made boundary-BDF-to-high-precision-ASCII-STL conversion the default whenever
  STL export is selected, with Cast3M's native STL block commented in generated
  DGIBI and exactly degenerate BDF triangles reported and omitted.
- Limited manual dataset naming inputs to DEAP fitting; CSV mode now derives
  and cross-checks them from filenames, while generated modes retain their
  established disabled defaults.
- Made measured-surface characterization parameter-free in the embedded tab:
  both aperture definitions, X/Y cubic-law paths, X/Y wall and mid-surface
  tortuosity, both X/Y Hurst estimators, and all other supported descriptors
  are calculated in one run. Editable scientific controls are now limited to
  optional synthetic-surface generation.
- Bound the read-only characterization results path dynamically to
  `<working directory>/characterization`, including direct tab access and
  working-directory changes, so a launch-time path cannot write results into
  the repository root.
- Converted all scientific Markdown equations to GitHub-compatible `$...$` and
  `$$...$$` delimiters so inline and displayed mathematics render instead of
  appearing as literal LaTeX text.

### Fixed

- Windows hosts with Smart App Control on: `environment-windows.yml` creates a
  Conda environment whose compiled packages (h5py, NumPy, SciPy, Matplotlib,
  PyWavelets, Pillow) are Anaconda's signed builds. Smart App Control can
  block the unsigned PyPI h5py wheel, so `import h5py` can fail in a pip
  `.venv`.
  `scripts/setup_windows.ps1` now warns when Smart App Control is on and checks
  that the installed packages import, instead of reporting success. The README
  troubleshooting section explains the Cast3M options under Smart App Control.
- `lcl_summary.json` and the `lcl_flow.py` command-line report are strict JSON:
  non-finite values are written as `null` instead of bare `NaN`/`Infinity`.
- The exported OpenFOAM `Allclean` deletes only directories whose whole name is
  a time value (it no longer matches names such as `2dir` or `0.orig`) and
  works when run as `sh Allclean`.
- Tests write into pytest's temporary folders instead of `_runtime/`. The
  Cast3M tests skip, with the reason, when the launcher exists but cannot run a
  one-line deck (for example when Windows blocks the Cast3M executable).
- The curvilinear-grid interpolation used for non-rectilinear surfaces tests
  only the cells whose bounding box holds each point instead of scanning every
  cell in Python; the results are unchanged.
- Run reports: `interface_counts_match` reads `by_construction` (it was set to
  `true` without a comparison), and `square_interface_edges_per_hole`, a copy
  of `hole_wall_edges_per_hole`, is removed.
- The LCL tab looks for the Cast3M launcher in the background, so a slow WSL
  lookup no longer freezes the window. WSL calls that time out return instead
  of hanging, and a distribution that did not answer is not asked again for
  two minutes.
- The Windows platform layer of the `linux` branch (`platform_runtime.py`,
  `bdf_compat.py`) is now shared by the `windows` branch. Merged BDFs drop
  zero-area CQUAD4 faces on Windows too.
- Large-field NASTRAN GRID coordinates of the Python backends are written in
  fixed point with the most digits that fit in 16 characters (about 1e-14 m
  absolute) instead of `%16.9E` (about 1e-10 m relative to 1). The exponent form
  collapsed thin graded layers near micron openings into zero-volume cells.
- Normalized the characterization `aperture_method` spelling before selecting
  hydraulic results, so values accepted by validation such as `Global-Z` no
  longer raise a `KeyError`.
- The characterization report and aperture figure now print `n/a` for the
  cubic-mean aperture when negative openings are retained, instead of failing
  while formatting an undefined value.
- The headless runner now names a missing required INI setting, for example
  `[run] working_directory`, instead of failing with an attribute error.
- Loading an unreadable or malformed characterization settings file now shows
  an error dialog instead of an unhandled exception.
- `scripts/validate_matlab_fitting.py` and `scripts/render_mesh.py` now show
  their usage description correctly; the former also reads its JSON fixtures
  as UTF-8 on every platform.
- Corrected MATLAB surface extraction and fitting parity, including time indexing,
  minimum neighbourhood size, rank handling and deterministic QR arithmetic.
- Preserved exact MATLAB contact clamping and accepted zero-span fits in preflight;
  the Python-only volume mesher now reports its positive-aperture restriction
  early.
- Fixed container startup by installing the minimal Debian Tk 8.6 runtime
  required by the preserved launcher and smoke-testing `import tkinter` while
  building the image; the supported container workflow remains headless.
- Fixed Windows setup when PowerShell discovers more than one `python`
  application: every resolved executable is now tested independently instead
  of being concatenated into one invalid command.

## [0.1.0-baseline] - 2026-07-10

### Added

- Current T13 Tkinter GUI and supporting Cast3M source files as a byte-preserved baseline.
- Existing four-file 50 × 50 CSV example input, plus verified no-hole and two-hole Cast3M runs.
- Installation, input/output, FISS, limitations, troubleshooting, and contribution documentation.
- Authentic GUI/workflow visuals and reproducible visual-generation scripts.
- SHA-256 preservation manifest and verifier.
- Non-invasive tests and GitHub Actions CI.

### Notes

- Computational logic and baseline source behavior were not changed.
- Cast3M and Gmsh remain external system dependencies.
- Large historical meshes, solver results, traces, and temporary run directories were intentionally excluded.
- This is a pre-refactor preservation release, not a claim of numerical validation or production readiness.

[Unreleased]: https://github.com/onajjar/dem-crack-surface-mesher/compare/v0.1.0-baseline...HEAD
[0.1.0-baseline]: https://github.com/onajjar/dem-crack-surface-mesher/releases/tag/v0.1.0-baseline
