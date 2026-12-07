# DEM Crack Surface Mesher

[![CI](https://github.com/onajjar/dem-crack-surface-mesher/actions/workflows/ci.yml/badge.svg)](https://github.com/onajjar/dem-crack-surface-mesher/actions/workflows/ci.yml)
[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![DOI](https://img.shields.io/badge/DOI-10.1016%2Fj.nucengdes.2025.114718-2F6F9F)](https://doi.org/10.1016/j.nucengdes.2025.114718)

A Windows and Linux desktop pipeline that loads CSVs, fits raw DEAP discrete-simulation
results in Python, or synthesizes structured crack surfaces; optionally
characterizes aperture, geometrical tortuosity, roughness, Hurst scaling,
additive wavelet scales, orientation, connectivity, and cubic-law hydraulic
proxies; converts the same
surface into Cast3M meshes; prepares a combined NASTRAN BDF for downstream CFD
import; and optionally evaluates crack flow with Cast3M's `FISS` operator.

> **Baseline status:** `v0.1.0-baseline` preserves the historical T13 program.
> `dem_crack_mesher/baseline/castem_pipeline_gui_t13.py` and the files listed in `BASELINE_SHA256SUMS`
> remain byte-for-byte protected; current additions are isolated in the
> scientific launcher, supporting modules, and explicitly additive sources.

## Where things are

Everything starts from one file in this folder:

```powershell
python dem_crack_mesher.py            # open the Scientific Workbench
python dem_crack_mesher.py --help     # list the other commands
```

The other commands run an INI configuration without a window (`headless`),
the LCL flow solver (`lcl-flow`), OpenFOAM export and runs (`openfoam-export`,
`openfoam-run`), DEAP fitting (`deap-fit`) and the original T13 GUI
(`baseline-gui`). The code is grouped by topic:

| Folder | What is in it |
|---|---|
| `dem_crack_mesher/app/` | the Workbench window and its tabs, and the headless INI runner |
| `dem_crack_mesher/surface/` | crack surfaces: DEAP fitting, MATLAB-compatible arithmetic, CSV and synthetic sources |
| `dem_crack_mesher/mesh/` | volume meshes: Python HEXA8 mesher, hole fills, chambers, STL and BDF output |
| `dem_crack_mesher/flow/` | flow through the crack: LCL solver and its Cast3M backend, OpenFOAM export and runs |
| `dem_crack_mesher/characterization/` | aperture, roughness, wavelet and flow statistics of a surface |
| `dem_crack_mesher/runtime/` | finding Cast3M and OpenFOAM on Windows, Linux and WSL |
| `dem_crack_mesher/baseline/` | the original T13 GUI and its icon, byte-for-byte unchanged |
| `source_codes/` | Cast3M decks (GIBIANE) and the FISS operator source |
| `examples/` | ready-to-run INI configurations with inputs and reference outputs |
| `docs/` | one guide per topic ([index](docs/README.md)), and the validation evidence |
| `scripts/` | setup (Windows, Linux), baseline and validation checks, figure tools ([index](scripts/README.md)) |
| `tests/` | the test suite (`python -m pytest`) |
| `legacy/matlab/` | the original MATLAB scripts |

[Repository layout](#repository-layout) lists every file.

## Citation

If this software or its crack-reconstruction workflow contributes to research,
analysis, or a publication, please cite the scientific article that introduces
the methodology:

> O. Najjar, T. Heitz, C. Oliver-Leblond, J.-L. Tailhan, G. Rastiello, and
> F. Ragueneau, “Three-dimensional crack reconstruction from Beam–Particle
> Model for CFD-based leakage assessment,” *Nuclear Engineering and Design*,
> vol. 448, article 114718, 2026.
> [https://doi.org/10.1016/j.nucengdes.2025.114718](https://doi.org/10.1016/j.nucengdes.2025.114718)

For the beam-particle/discrete-element formulation underlying the DEM
microcracking simulations, also cite:

> M. Vassaux, C. Oliver-Leblond, B. Richard, and F. Ragueneau,
> “Beam-particle approach to model cracking and energy dissipation in concrete:
> Identification strategy and validation,” *Cement and Concrete Composites*,
> vol. 70, pp. 1–14, 2016.
> [https://doi.org/10.1016/j.cemconcomp.2016.03.011](https://doi.org/10.1016/j.cemconcomp.2016.03.011)

GitHub-compatible citation metadata are provided in
[`CITATION.cff`](CITATION.cff), and ready-to-use BibTeX entries are available in
[`CITATION.bib`](CITATION.bib).

![Scientific workbench showing dynamic circle, rectangle, triangle, and regular-polygon controls](docs/assets/scientific-workbench.png)

## What it does

- Selects an existing four-CSV dataset, reconstructs a DEAP crack surface with
  the MATLAB-compatible Python quadratic LOESS fit, synthesizes legacy or
  directional/non-Gaussian opposing fractal walls, or creates two constant-Z
  planes.
- Materializes every source as the same canonical `xrange`, `yrange`, `zfit_zmax`, and `zfit_zmin` matrices expected by the preserved Cast3M templates.
- Optionally characterizes the reconstructed surface before meshing—or without
  meshing—and exports reproducible statistics, diagnostics, reports, and
  statistically representative synthetic realizations.
- Patches parameters only inside the marked `Main Program` section of a `.dgibi` template.
- Invokes Cast3M through its native launcher on Windows or Linux (on Windows, also a Linux
  Cast3M in WSL) and streams solver output into the GUI.
- Creates a crack volume mesh and named boundary-surface meshes in NASTRAN BDF format.
- Supports zero, one, or multiple through-holes. The scientific mode accepts circles, rotated rectangles, rotated equilateral triangles, and regular polygons with any integer side count ≥ 3.
- Optionally exports MED/STL, combines volume and boundary BDF cards, and opens the selected mesh in Gmsh.
- Optionally exports any mesh as a ready-to-run OpenFOAM case (OpenFOAM.com or
  OpenFOAM.org): polyMesh with named patches and zones, laminar incompressible or
  compressible setup, flow-rate monitors and an `Allrun` script.
- Solves the local cubic law (LCL) on the crack surface inside the tool: mass
  flow, hydraulic opening, and pressure, temperature and velocity fields, on the
  inclined or projected plane, with a modification factor `eta` that can be a
  function of the opening. The built-in solver needs no external program;
  Cast3M can solve the same problem when it is installed.
- Runs a separate, optional `FISS` flow calculation from the same canonical surface grids and post-processes solver text results into plots or HDF5.

## Workflow

![Workflow: surface sources, canonical surface and Workbench, then characterization, mesh, LCL flow and FISS flow](docs/assets/workflow.png)

Each branch below the Workbench is optional and runs from the same canonical surface. The figure is drawn with PlantUML from [docs/workflow.puml](docs/workflow.puml).

## Surface source modes

The scientific launcher changes its visible inputs with the selected source:

| Source | Required geometry inputs | Z definition |
|---|---|---|
| Existing CSV | Four equally shaped matrices | Values supplied by the dataset |
| Raw DEAP results | `deap_post.h5`, `deap_output.h5`, fit parameters, and boundary | Python-fitted lower and upper crack faces |
| Synthetic fractal | Grid/extent, X/Y exponents and roll-off, wall RMS/correlation, marginal distribution, aperture bounds, seed | Correlated or independent opposing walls with variable aperture |
| Constant Z planes | Grid points, X/Y size and center, lower Z, upper Z | No fluctuations |

For a two-dimensional surface graph embedded in three dimensions, the
implemented relation is `D = 3 - H`, with `0 < H < 1` and `2 < D < 3`.
Equal X/Y exponents, equal wall RMS values, Gaussian heights, correlation one,
and blank roll-off wavelengths retain the original parallel-wall result
byte-for-byte. Directional exponents, paired roll-off wavelengths,
Gaussian/uniform/Laplace/lognormal marginals, and wall correlation extend the
model to anisotropic independently rough walls. The seed makes every
realization reproducible, while the report records achieved statistics.

An exponent defines scale dependence, not vertical magnitude, so RMS height cannot be inferred from `H` or `D`. Likewise, a positive aperture is required for Cast3M volume meshing. In constant mode the lower wall may be `z = 0` everywhere, but the upper wall must be greater than the lower wall.

![Legacy isotropic, advanced independently rough, and constant-plane crack-wall sources](docs/assets/synthetic-surface-comparison.png)

The committed examples were executed with Cast3M 25 and the same circle/rectangle hole configuration:

| Source | Cast3M elapsed | Surface quads | Volume HEXA8 | Hole interfaces | Residual seams |
|---|---:|---:|---:|---|---:|
| Fractal, `H=0.8` (`D=2.2`) | 15.075 s | 2,590 | 5,180 | `28=28`, `32=32` | 0 |
| Constant, `zmin=0`, `zmax=2e-4` | 10.364 s | 2,590 | 5,180 | `28=28`, `32=32` | 0 |

All 5,180 HEXA8 elements and all 41,440 evaluated element corners in each real BDF had consistent positive, non-zero Jacobians. Cast3M returned `0` at error level `0` and also emitted its existing signalling `IEEE_INVALID_FLAG` notice. These checks establish execution and interface topology, not full integration-point quality or CFD suitability.

```powershell
python dem_crack_mesher.py --headless examples\surfaces\fractal-hurst.ini
python dem_crack_mesher.py --headless examples\surfaces\fractal-advanced.ini
python dem_crack_mesher.py --headless examples\surfaces\constant-planes.ini
```

See [Structured surface generation](docs/surface-generation.md) for the spectral model, wall construction, units, reproducibility contract, and limitations.

### MATLAB-free DEAP fitting

For each application, select either `deap` to fit raw discrete-simulation HDF5 results in Python or `csv` to bypass fitting and use an existing quartet. The four bundled DEAP applications reproduce every archived MATLAB grid and face value within `1e-12 m`; the maximum observed face error is `4.55e-15 m`. See [Python DEAP crack-surface fitting](docs/deap-surface-fitting.md), the [four runnable application packages](examples/deap/README.md), and the [machine-readable integrated validation report](docs/validation/deap-surface-report.json).

The `1_simple` case was additionally meshed end to end with Cast3M 2025.0 in both modes. Both completed at error level `0` with no missing outputs and produced byte-identical combined BDFs; Gmsh 4.15.0 accepted that BDF with a headless `-check`. The sanitized [integration report](docs/validation/deap-simple-castem-integration.json) records commands, timings, SHA-256, byte size, card counts, and Gmsh return code.
The report preserves the earlier merger result. The maintained merger
additionally omits the 76 zero-area side shells at the exactly closed crack
front, leaving 798 non-zero `CQUAD4` cards while preserving every fitted value
and volume cell.

![Integrated Python fit compared with archived MATLAB surfaces](docs/assets/deap-surface-comparison.png)

## MATLAB surface and contact verification

The September 2026 review corrected surface extraction and fitting arithmetic
that could change wall geometry and contact decisions. The complete 216-case
MATLAB reference comparison passes, with zero differing contact decisions.
Both platform versions pass native Windows/Linux CI on Python 3.10 and 3.13.

See the [assessment, figures and reproducible evidence](docs/validation/matlab-parity-2026-09-06/README.md)
and the [PDF report](docs/validation/matlab-parity-2026-09-06/report.pdf).
Contact surfaces retain MATLAB's zero aperture. The Python-only HEXA8 mesher
requires positive aperture and now reports closed-contact inputs at preflight.

## Verified baseline executions

### No-hole example

The example was run on 2026-07-10 by driving the unchanged GUI path with Cast3M annual version 2025.0 (launcher version `25`), `nelem_x=1`, `nelem_y=1`, `nelem_z=1`, no holes, no MED/STL export, Gmsh launch disabled, and BDF merge enabled.

| Result | Recorded value |
|---|---:|
| Process return code | `0` |
| Cast3M error level | `0` |
| GUI-observed elapsed time | 10.774 s |
| Combined BDF size | 2,742,398 bytes |
| Combined BDF cards | 15,000 `GRID`; 4,802 `CHEXA`; 5,194 `CQUAD4`; 6 `PSHELL` |

Cast3M also emitted a signalling `IEEE_INVALID_FLAG` after its normal stop. The run proves that this host executed the pipeline and produced the recorded files; it does not establish numerical accuracy, mesh quality, or downstream CFD compatibility. The sanitized [run report](examples/output/run-report.json), generated DGIBI, and combined BDF are committed with checksums.

![Exterior rendering of the real Cast3M volume BDF from the verified run](docs/assets/mesh-preview.png)

### Multiple-hole example

The same CSV quartet was also run through the unchanged GUI with two circular holes: `(-0.20, 0.20, 0.07)` and `(0.20, -0.20, 0.07)` as `(cx, cy, r)`. Cast3M returned `0`, stopped at error level `0`, exported two hole-surface BDFs, and the integrated merge produced a 2,917,106-byte combined BDF with 15,672 `GRID`, 5,190 `CHEXA`, 5,710 `CQUAD4`, and 8 `PSHELL` cards.

![Top view of the real Cast3M two-hole volume mesh](docs/assets/multiple-holes-mesh-preview.png)

The two-hole run carried the same `IEEE_INVALID_FLAG` notice and the same validation boundary as the no-hole run. See the [multiple-hole guide](examples/multiple-holes/README.md) for exact GUI values, a machine-readable configuration, reproduction commands, published output checksums, and the sanitized run report.

### Scientific launcher and accelerated hole path

`python dem_crack_mesher.py` opens the Scientific Workbench
(`dem_crack_mesher/app/castem_pipeline_gui_scientific.py`), the single launcher
for the enhanced workflow. It keeps the historical T13 GUI unchanged while offering the
original reference mode, the fast bulk Python-hole + Cast3M mode, and a
source-free Python-only HEXA8 mode. Optional inlet/outlet chambers are
available from the same interface.

```powershell
python dem_crack_mesher.py
```

Select **Python-only HEXA8 — no DGIBI, Cast3M, or Gmsh** to construct the
complete volume directly in NumPy. This mode preserves the structured
`elements_x`, `elements_y`, and `elements_z` controls, Cast3M-equivalent
endpoint-density grading through Z, conformal inflated holes, all chamber
dimensions/counts/ratios, named BDF boundaries, safe STL conversion, optional
MED output, and BDF merging. It always writes `python_mesh_preview.png` instead
of requiring an external viewer.

The documented source-free chamber case runs without either source-file entry:

```powershell
python.exe .\dem_crack_mesher.py --headless `
  .\examples\python-only-chambers\run.ini --validate-only
python.exe .\dem_crack_mesher.py --headless `
  .\examples\python-only-chambers\run.ini
```

Numbering-independent validation against the reviewed Cast3M chamber mesh
found the same 830,579 referenced coordinates within `5.0e-10`, the same
798,400 HEXA8 connectivities, both 68,600-element chamber volumes, and all 24
named boundary topologies and CQUAD4 windings. All HEXA8 elements passed
eight-point Jacobian checks (minimum scaled Jacobian `0.4115766`). The recorded
mesh phase was
`12.002 s` in Python versus `147.959 s` in Cast3M, a `12.33×` speed-up. See the
[method and validation guide](docs/python-only-meshing.md) and the committed
[validation summary](examples/python-only-chambers/validation-summary.json).

For enabled holes, Python detects each outer contour, subdivides every fill-boundary edge with the matching `nelem_x`/`nelem_y` background count, projects the refined rays onto the selected circle or polygonal wall, constructs all radial layers with vectorized interpolation, and writes complete lower/upper/mean `CQUAD4` fill meshes to three small NASTRAN BDF files. Cast3M bulk-loads them with `LIRE 'NAS'`; the generated DGIBI contains no per-point `POIN` statements and does not call the expensive `REGL`, `INT_COMP`, or `DISPLACE` hole path. Reused working directories are isolated by archiving prior fixed-name mesh artifacts, and the GUI verifies the complete expected output manifest before reporting success.

`num_el_fill` sets the radial layer count. `re_fact_hole` is enforced as the outermost-to-hole-adjacent cell-width ratio using a geometric progression. With the documented `num_el_fill=5` and `re_fact_hole=5`, the outer-to-hole layer fractions are `0, 0.382406, 0.638136, 0.809153, 0.923519, 1`, giving an exact outer/inner width ratio of 5.

A standalone two-hole reproduction remains available for automated verification:

```powershell
python scripts\run_python_holes_example.py --clean
```

Enable **inlet and outlet chambers** in the same Mesh & holes tab, or use the
one-click **Python-only chamber example** preset. In both Cast3M modes,
`source_codes/castem_tool.dgibi` remains the one maintained mesh source and
owns its guarded `opti_chamb` construction. In Python-only mode,
`dem_crack_mesher/mesh/python_volume_mesher.py` independently constructs the equivalent topology and
does not read that source. Both implementations write separate inlet/outlet
volumes and named boundary BDFs. The shared height is split above and below the
crack; inlet/outlet lengths, height/length cell counts, and four grading ratios
remain independently configurable.

![Embedded inlet and outlet chamber controls](docs/assets/scientific-workbench-chambers.png)

On the documented 50 × 50 CSV input with two holes and Cast3M 25, the conformal bulk-hole benchmark produced:

| `nelem_x = nelem_y` | Reference | Scientific bulk | Speed-up | Angular edges/hole |
|---:|---:|---:|---:|---:|
| 1 | 17.900 s | 9.729 s | 1.84× | 32 |
| 2 | 63.403 s | 14.038 s | 4.52× | 64 |
| 4 | 247.458 s | 40.640 s | 6.09× | 128 |

Python preparation took at most 0.054 s. The angular count now scales with the background edge refinement, deliberately adding cells for `r>1`: the scientific r=2 export has 9,740 surface quads and 19,480 volume hexes, versus 9,420 and 18,840 in the nonconformal reference construction. Recreate all six measurements with `--clean`, or retain the verified baseline cases and refresh only the scientific cases with `--reuse-baseline`:

```powershell
python scripts\benchmark_hole_optimization.py --clean
python scripts\benchmark_hole_optimization.py --reuse-baseline
```

This is an optimization, not a claim of byte-identical output: the non-planar 3D hole fill is a Python-generated `CQUAD4` mesh rather than Cast3M's planar `CERC`/`REGL` construction followed by displacement. Validate mesh quality and downstream CFD behavior for your geometry before production use. See the [method](docs/python-hole-interpolation.md) and [provisional verification](docs/provisional-verification.md).

### Real mesh comparison

The following image is rendered directly from the independently generated r=1 benchmark BDFs—not synthetic geometry. It uses matched cameras for the reference and optimized cases, with overall top views, enlarged first-hole inflation details, and isometric views.

![Actual Cast3M BDF comparison: baseline reference on the left and scientific bulk-hole run on the right](docs/assets/mesh-comparison-baseline-vs-python-holes.png)

At this r=1 refinement, both exports contain 5,190 `HEXA8` volume cells and 2,595 maximum-surface `CQUAD4` cells. The scientific export contains fewer BDF nodes (10,864 vs 15,672), retains all five inflated radial layers, and completed in 9.729 s rather than 17.900 s. At higher refinement, the scientific path intentionally adds angular hole cells to remain conformal. These comparisons do not prove numerical equivalence or general mesh quality.

The r=2 comparison below shows the corrected 64-edge circular interface. The additional scientific cells are intentional: they replace the former 32-to-64 hanging-node transition with equal edge counts.

![Actual refinement-2 comparison: former nonconformal reference on the left and corrected conformal scientific mesh on the right](docs/assets/mesh-comparison-r2-conformal.png)

Regenerate the image from the actual benchmark outputs:

```powershell
python -m pip install -r requirements-visuals.txt -c constraints-baseline.txt
python scripts\render_hole_mesh_comparison.py
python scripts\render_hole_mesh_comparison.py --refinement 2 --output docs\assets\mesh-comparison-r2-conformal.png
```

### Generalized hole shapes

The enhanced Python mode changes each row's active controls according to its shape:

| Shape | Per-hole controls |
|---|---|
| Circle | center, radius |
| Rectangle | center, width, height, rotation |
| Equilateral triangle | center, side length, rotation |
| Regular polygon | center, side count, circumradius, rotation |

![Real Cast3M mesh containing a circle, rotated rectangle, triangle, and regular hexagon](docs/assets/all-hole-shapes-mesh.png)

This image is rendered from the real four-shape Cast3M volume BDF. Its final maximum surface has matching square/hole-wall counts of `44=44`, `56=56`, `56=56`, and `56=56`, with zero residual square/fill boundary edges for every shape. Reproduce it with [the all-shapes INI](examples/shaped-holes/all-shapes.ini) or select **Load all shape examples** in the workbench.

### Scientific workbench

The scientific workbench is the single launcher for enhanced use. It separates
geometry, mesh/holes, characterization, run/results, and FISS flow into focused tabs; dynamically
exposes CSV, Python-fitted DEAP, fractal, or constant-plane inputs; and opens a
single embedded non-blocking **Characterization** tab. Users can
characterize only, characterize then continue directly to mesh, save/reload
synthetic settings, cancel expensive work, generate synthetic cracks, and
export reports without adding MATLAB as a runtime dependency. Measured-crack
analysis requires no parameter entry: both aperture definitions, X/Y hydraulic
paths, X/Y tortuosities, both X/Y Hurst methods, and additive 2D wavelet
decompositions run automatically.
All characterization artifacts are written to
`<selected working directory>\characterization`.

```powershell
python.exe .\dem_crack_mesher.py
```

![Current scientific workbench walkthrough covering advanced fractal inputs, geometry, mesh controls, characterization, run results, and FISS setup](docs/assets/demo.gif)

![Scientific workbench: directional roll-off, non-Gaussian, independent-wall fractal definition](docs/assets/scientific-surface-fractal.png)

![Scientific workbench: mesh and hole controls](docs/assets/scientific-workbench.png)

![Scientific workbench: backend-neutral run controls and live solver log](docs/assets/scientific-workbench-run-results.png)

See [docs/scientific-workbench.md](docs/scientific-workbench.md) for use, scope, and safety notes.
Scientific definitions are documented in
[docs/characterization.md](docs/characterization.md); synthetic
generation is documented in
[docs/synthetic-crack-generation.md](docs/synthetic-crack-generation.md).
The comprehensive
[physical equations report](docs/characterization-equations.md)
defines every estimator, unit, assumption, and output field and is copied into
each characterization results folder as `characterization_equations.md`.
Full-resolution wavelet surfaces are stored by field, scale, and orientation
under `wavelet_decomposition/`; each coarse-plus-detail sum is verified against
its input field.
The [automatic analysis and example guide](examples/characterization/AUTOMATIC_ANALYSIS_GUIDE.md)
explains every result and every synthetic-only input.

### Headless text-file runner

The same scientific mesh and FISS settings can be supplied in a plain INI file, with no Tk window:

```powershell
python dem_crack_mesher.py --headless examples\scientific-run.ini --validate-only
python dem_crack_mesher.py --headless examples\scientific-run.ini
python dem_crack_mesher.py --headless examples\chambers\run.ini --validate-only
python dem_crack_mesher.py --headless examples\chambers\run.ini
python dem_crack_mesher.py --headless examples\python-only-chambers\run.ini --validate-only
python dem_crack_mesher.py --headless examples\python-only-chambers\run.ini
python dem_crack_mesher.py --headless examples\deap\1_simple\run.ini --surface-mode deap --validate-only
python dem_crack_mesher.py --headless examples\deap\1_simple\run.ini --surface-mode csv --validate-only
```

The committed configurations list every surface, path, mesh, hole, chamber,
export, merge, Gmsh, and FISS option. The five `[naming]` values are manual inputs only
for DEAP fitting; CSV mode derives them from all four canonical filenames, and
generated surface modes retain the established defaults. Paths are resolved
relative to the INI file. Set `operation` to `mesh`, `fiss`, or `both`. For
`mesh mode = python_only`, `mesh_template` may be omitted and
`open_gmsh = false` is required because an internal PNG preview is generated.
The `python` and `reference` modes retain their Cast3M source/executable
requirements. See the
[headless runner guide](docs/headless-runner.md).

Use `operation = characterize` to calculate and export characteristics without
starting Cast3M, or `operation = characterize_and_mesh` to run the optional
stage and then mesh the unchanged `SurfaceGrid`. The `[characterization]` and
`[synthetic]` sections in `examples/scientific-run.ini` document every option.

### OpenFOAM case export

Tick **Export an OpenFOAM case** on the Mesh tab, or set
`export_openfoam = true` in `[mesh]` with an optional `[openfoam]` section, and
every successful mesh run also writes `openfoam_case\` in the working
directory. An existing run directory or merged BDF can be exported from the
command line:

```powershell
python dem_crack_mesher.py openfoam-export path\to\run_directory --solver rhoSimpleFoam --openfoam-version org
python dem_crack_mesher.py --headless examples\openfoam\run.ini
```

The case is written on either system. **Run case in OpenFOAM** on the Mesh
tab, `run_openfoam = true` in `[mesh]`, or `python dem_crack_mesher.py openfoam-run
path\to\openfoam_case` runs it with OpenFOAM installed natively on Linux, or in a
WSL 2 distribution on Windows (see [Windows and WSL](docs/windows-wsl.md)), and
reports the final flow rates; Docker also works.
The exporter merges coincident nodes,
splits only the warped thin hexahedra that would fail OpenFOAM's face-pyramid
test, maps the crack, hole and chamber boundaries to `inlet`, `outlet`,
`lowerWall`, `upperWall`, `sideWalls`, `holeN` and chamber-wall patches, and
writes `simpleFoam`/`rhoSimpleFoam` (OpenFOAM.com) or `foamRun` (OpenFOAM.org)
cases. See the [OpenFOAM export guide](docs/openfoam-export.md) and
[`examples/openfoam/`](examples/openfoam/README.md).

### Local cubic law flow

The **LCL flow** tab, or `operation = lcl` (or `[lcl] enabled = true`) in a
headless file, solves `div(K grad P^2) = 0` on the surface grid selected in
tab 1 and post-processes the result in the tool:

```powershell
python dem_crack_mesher.py --headless examples\lcl\run.ini
python dem_crack_mesher.py lcl-results _runtime\lcl-example\lcl_results        # fields, profiles, flow curve
python dem_crack_mesher.py lcl-flow x.csv y.csv zmin.csv zmax.csv --set "eta=min(1,(e_um/100)**1.2)"
```

`K` is written on the inclined mid-surface (`K = eta e^3/12 sqrt(det G) G^-1`)
or on the projected plane (`K = eta e^3/12 I`), with the wall-normal or the
vertical opening. `eta` is a number, an expression of the local opening or a
table. **Post-process results** shows the pressure, temperature and velocity
fields as maps with streamlines or on the 3D mid-surface, the profiles along
the flow and the flow curve. `backend = castem` solves the same finite-element
problem with Cast3M when it is installed. See the
[LCL guide](docs/lcl-flow.md) and [`examples/lcl/`](examples/lcl/README.md).

## Requirements

| Component | Requirement | Purpose |
|---|---|---|
| Operating system | Windows or Linux | Native Cast3M, Gmsh and OpenFOAM launchers are selected per platform; Python-only meshing needs no external solver. |
| Python | 3.10 or newer, with Tkinter | The source uses Python 3.10 type syntax and a Tk desktop GUI. |
| Python packages | NumPy, SciPy, Matplotlib, meshio | Core arrays, validation, plotting, and optional Python-only MED export. |
| HDF5 support | h5py | Required for raw DEAP fitting and TXT-to-HDF5 FISS post-processing. |
| Visual recreation | Pillow, PyVista/VTK | Optional; needed only to recapture selected documentation assets. |
| Cast3M | A compatible local installation (on Windows, also a Linux Cast3M in WSL 2) | Required only for `python`/`reference` meshing and `FISS`; not needed by `python_only`. |
| OpenFOAM | Optional: native on Linux, in a WSL 2 distribution on Windows | Runs exported cases from the tool; exporting does not need it. |
| Gmsh | Optional local installation | Used only for Cast3M-mode viewing; not needed by `python_only`. |

The audited development host used Python 3.13.5, Tk 8.6, NumPy 2.1.3,
Matplotlib 3.10.0, h5py 3.12.1, meshio 5.3.5, Cast3M 25, and Gmsh 4.15.2.
These versions describe the validated host, not a claim of exclusive
compatibility.

## Docker (no host Python required)

The repository also provides a Linux-container image that runs identically
from Windows Docker Desktop and Linux Docker Engine. It packages Python 3.11
and the recorded dependencies, so neither `python.exe`, Conda, nor the optional
Windows `py` launcher is used on the host:

```console
docker compose build
docker compose run --rm mesher --headless examples/docker/constant-planes.ini --validate-only
docker compose run --rm mesher --headless examples/docker/constant-planes.ini
```

Generated files from the complete example persist in `container-output` even
though `--rm` removes the container. The container supports headless
source-free Python workflows; use native installation for the Tk desktop,
Cast3M/FISS, or the external Gmsh viewer. The [Docker and container guide](docs/docker.md)
starts with `hello-world` and a disposable Python example, then explains
images, containers, bind mounts, Windows/Linux commands, diagrams, custom
cases, and troubleshooting.

## Installation

Get the code. The `main`, `windows` and `linux` branches hold the same version,
so the default clone is enough:

```console
git clone https://github.com/onajjar/dem-crack-surface-mesher.git
cd dem-crack-surface-mesher
```

A downloaded ZIP archive works the same way: open a terminal in its folder.

### Windows

Run the setup from the repository root, not from `C:\Windows\System32`. The
recommended setup script locates every available `python`, `py -3`, or
`python3` application in command-search order, tests each independently,
requires Python 3.10 or newer, creates `.venv` in the repository root, and
installs the recorded runtime dependencies:

```powershell
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\scripts\setup_windows.ps1
.\.venv\Scripts\Activate.ps1
```

The execution-policy override applies only to that setup process; it does not
change the user or machine policy.

The `py` launcher is not required. To perform the same setup manually with the
active Python interpreter, use:

```powershell
python --version  # Must be 3.10 or newer
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -r requirements.txt -c constraints-baseline.txt
```

If the prompt begins with `(base)`, Conda is active and its `python` command can
be used. Alternatively, create a dedicated Conda environment instead of
`.venv`. `environment-windows.yml` installs the recorded versions from the
Anaconda `defaults` channel, whose binaries are code-signed, so it also works
when Smart App Control is on (see [Troubleshooting](#troubleshooting)):

```powershell
conda env create -f environment-windows.yml
conda activate dem-crack-mesher
```

OpenFOAM and a Linux Cast3M can run inside WSL 2; see
[Windows and WSL](docs/windows-wsl.md).

### Linux

```bash
./scripts/setup_linux.sh
```

The script uses `PYTHON_BIN` when set, otherwise tries `python3` and then
`python`, requires Python 3.10 or newer, creates `.venv`, and installs the
recorded runtime dependency versions. It resolves the repository from its own
location, so it does not create `.venv` in the caller's working directory. To
install manually, run:

```bash
python3 -m venv .venv
. .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt -c constraints-baseline.txt
```

When Conda is active, replace `python3` with `python`, or create a dedicated
environment instead of `.venv`:

```bash
conda create -n dem-crack-mesher python=3.11
conda activate dem-crack-mesher
python -m pip install --upgrade pip
python -m pip install -r requirements.txt -c constraints-baseline.txt
```

On Debian or Ubuntu, `sudo apt install python3-venv python3-tk` provides
`venv` and the Tk GUI toolkit. The [Linux guide](docs/linux.md) covers
diagnostics and the Linux checks.

### Both systems

The committed constraints reproduce the recorded top-level package versions.
Omit `-c constraints-baseline.txt` only when intentionally selecting the newest
compatible dependency versions.

Cast3M is resolved in this order:

1. `CASTEM_PATH`, pointing to the launcher (`castem25.bat`, `.cmd` or `.exe` on
   Windows, `castem25` on Linux) or a directory containing it.
2. The launcher for the version field (`castem25`, `castem2025` or `castem`) on
   `PATH`. `25` and `2025` both select version 25.
3. The standard installation folders: `C:\Cast3M\PCW_25\bin` on Windows;
   `/u/logiciels/CASTEM`, `/opt/cast3m`, `/opt/CASTEM` and `/usr/local/cast3m`
   on Linux.

On Windows, a Linux Cast3M inside WSL 2 replaces a Windows launcher that is
missing or cannot run; `CASTEM_PATH=wsl:/path/to/castem25` or
`CASTEM_BACKEND=native|wsl` choose explicitly (see
[Windows and WSL](docs/windows-wsl.md)).

Gmsh is resolved from `GMSH_PATH`, `PATH`, or the standard installation folders
(`Program Files` on Windows; `/usr/bin`, `/usr/local/bin` and `~/.local/bin` on
Linux).

Example environment overrides:

```powershell
$env:CASTEM_PATH = 'path\to\castem25.bat'
$env:GMSH_PATH = 'path\to\gmsh.exe'
```

```bash
export CASTEM_PATH=/path/to/castem25
export GMSH_PATH=/path/to/gmsh
```

## Quick start

Launch the Scientific Workbench from the repository folder (the documented example paths are relative to it):

```powershell
python dem_crack_mesher.py
```

On Linux, `./scripts/run_linux.sh` does the same with the `.venv` made by the
setup script (or `python3 dem_crack_mesher.py` in an active environment).

The immutable `dem_crack_mesher/baseline/castem_pipeline_gui_t13.py` remains
available (`python dem_crack_mesher.py baseline-gui`) when an exact
historical-baseline run is required. It is the historical Windows program; the
Workbench runs its unchanged numerics through the native launchers on both
systems.

Then:

1. Choose **Load documented example**, **Python-only chamber example**, or
   **DEAP fitting example**; **Fractal example** loads the advanced directional
   source-free case. Python-only is the initial backend. Its Cast3M source,
   source-browser, launcher-version, and Gmsh controls are inactive because
   that backend reads none of them. Selecting either Cast3M mode restores those
   controls. The DEAP action loads the bundled `1_simple` raw-HDF5 fitting case.
2. Choose a fresh working directory. Generated meshes can be large and existing names may be replaced.
3. Select **CSV files**, **Fit DEAP results (Python)**, **Synthetic fractal**, or **Constant Z planes**. For DEAP fitting, put `deap_post.h5`, `deap_output.h5`, and normally `input.boundary` in the working directory; for CSV mode, select the four existing matrices.
4. For DEAP fitting, enter `re_ti`, `re_crpa`, `re_smfa`, `re_numspa`, and
   `re_opmin`. In CSV mode these read-only values are decoded from the four
   filenames and cross-checked automatically.
5. Review mesh density, holes, chambers, inflation, export, merge, and backend.
   **Python-only HEXA8** applies the same controls without Cast3M or Gmsh and
   writes its own preview. **Bulk Python hole mesh** keeps the established
   Cast3M volume path and activates `opti_chamb` for chambers.
6. Validate inputs, select **Run converter**, and monitor the streamed log.

See [examples/README.md](examples/README.md) for the shared input/output policy,
[examples/chambers/README.md](examples/chambers/README.md) for the chamber
workflow, [examples/python-only-chambers/README.md](examples/python-only-chambers/README.md)
for the source-free equivalent, [examples/deap/README.md](examples/deap/README.md) for the four
raw-DEAP applications and fit/CSV switch,
[examples/surfaces/README.md](examples/surfaces/README.md) for generated
sources, and [examples/multiple-holes/README.md](examples/multiple-holes/README.md)
for the two-hole walkthrough. The
[single-mesh-source contract](docs/single-mesh-source.md) documents chamber
activation, source ownership, and reproducible verification.

## Surface input contract

Each input is a headerless, comma-delimited numeric matrix. The four matrices must have the same rectangular shape and at least two rows and two columns.

| Input | Meaning at grid index `(i, j)` |
|---|---|
| `xrange` | x coordinate |
| `yrange` | y coordinate |
| `zfit_zmax` | upper crack-surface z coordinate |
| `zfit_zmin` | lower crack-surface z coordinate |

The Cast3M templates derive:

```text
mean surface = (zfit_zmax + zfit_zmin) / 2
opening      =  zfit_zmax - zfit_zmin
```

Use decimal points, finite values, compatible coordinate grids, and `zfit_zmax >= zfit_zmin`. The scientific launcher validates file existence, equal matrix shape, finite values, wall ordering, generated-mode bounds, and hole topology before starting Cast3M. These structural checks are not a physical acceptance test.

DEAP, fractal, and constant modes create the same four matrices in `_generated_surface_inputs` below the selected run directory. DEAP mode also records `deap-fit-report.json`. `points_x` and `points_y` are point counts; the unrefined structured grid therefore has `(points_x - 1) × (points_y - 1)` cells. Generation never edits the source templates or the documented CSV dataset.

The unchanged post-processing converts x/y/z coordinates to centimetres and opening to micrometres for plots, so it implicitly treats the CSV coordinate values as metres.

The selected source filenames may be arbitrary. Before execution, the GUI copies them to names of this form:

```text
xrange_ti{ti}_crpa{crpa}_smfa{smfa_int}_numsp{numspa}_opmin{opmin_int}.csv
yrange_ti{ti}_crpa{crpa}_smfa{smfa_int}_numsp{numspa}_opmin{opmin_int}.csv
zfit_zmax_ti{ti}_crpa{crpa}_smfa{smfa_int}_numsp{numspa}_opmin{opmin_int}.csv
zfit_zmin_ti{ti}_crpa{crpa}_smfa{smfa_int}_numsp{numspa}_opmin{opmin_int}.csv
```

Here `smfa_int = round(re_smfa * 100)` and `opmin_int = round(re_opmin * 1e6)` in Python. Use values whose scaled forms are exact integers; the unchanged Cast3M templates use `ENTI`, which can otherwise disagree with Python rounding.

## Mesh outputs

With a Cast3M backend or the source-free Python-only backend, a successful run
writes the same named mesh family:

| Output | Description |
|---|---|
| `castem_mesh_v.bdf` | Volume mesh. |
| `castem_mesh_surf_min.bdf`, `castem_mesh_surf_max.bdf` | Lower and upper crack surfaces. |
| `castem_mesh_surf_mean.bdf` | Mean surface; intentionally excluded from the integrated merge. |
| `castem_mesh_surf_xmin.bdf`, `..._xmax.bdf`, `..._ymin.bdf`, `..._ymax.bdf` | Side boundaries. |
| `castem_mesh_surf_trou_{n}.bdf` | One boundary per configured hole. |
| `castem_mesh_v_inlet.bdf`, `castem_mesh_v_outlet.bdf` | Separate chamber volumes when chambers are enabled. |
| `castem_mesh_surf_inlet_*.bdf`, `castem_mesh_surf_outlet_*.bdf` | Chamber interface, remote, top, bottom, and X-side boundaries. |
| `combined_ti...bdf` | Optional merged volume and boundary BDF. |
| `castem_mesh_v.med` | Optional MED volume mesh. |
| `castem_mesh_surf_*.stl` | Optional triangulated surface exports. |
| `openfoam_case\` | Optional OpenFOAM case (`constant\polyMesh`, `0`, `system`, `Allrun`, `openfoam_export.json`). |
| `mesh_frame.json` | Coordinate frame of the delivered meshes and the converted files. |
| `lcl_results/` | Optional local cubic law results (`lcl_results.h5`, `lcl_summary.json`, `lcl_flow_curve.csv`, field CSVs and figures). |

The meshes are delivered in the original DEAP axes by default
(`[mesh] output_frame = deap`): the fit reorients the crack so that its plane is
`x-y` and its opening `z`, and the outputs undo that permutation (fit
orientation `ZX`: fitted `x, y, z` -> DEAP `Z, X, Y`). `output_frame = fitted`
keeps the fitting frame. See [Mesh coordinate frame](docs/mesh-coordinate-frame.md).

The combined file is a NASTRAN BDF assembled by the maintained merger. Before
the file is exposed to a CFD importer, the merger omits only `CQUAD4` records
with fewer than three distinct nodes. Cast3M can emit these zero-area shells
where a DEAP crack front closes exactly; removing them changes neither volume
cells nor non-zero boundary geometry, and the separate Cast3M BDFs remain
untouched. This normalization improves Gmsh/CFD importer compatibility, but it
does not automate an Ansys CFX import or replace application-specific mesh
quality checks.

## Optional FISS flow calculation

The **Calcul (FISS)** path is a separate Cast3M run over the same selected surface after materialization to the canonical four-grid contract; it does not consume the merged BDF. Choose `source_codes\fuite_fissure.dgibi` as its template.

The unchanged GUI exposes:

- Flow/friction models `POISEU_BLASIUS`, `POISEU_COLEBROOK`, `POISEU_GELAIN_2008`, `POISEU_GELAIN_2012`, `POISEU_RIZKALLA`, and `FROTTEMENT1` through `FROTTEMENT4`.
- Perfect (`PARF`) or real (`REEL`) gas choices.
- Mass (`MASS`) or film (`FILM`) condensation choices.
- Single values or ranges for upstream total pressure and inlet temperature.
- Downstream pressure, upstream steam pressure, wall temperature, line subdivision, and model-dependent material inputs.

The template builds lines through the crack, derives local opening and extent, and calls the Cast3M `FISS` operator. It exports geometry series and the fields `P`, `PV`, `TF`, `X`, `U`, `H`, `Q`, `QA`, `QE`, `RE`, and `F`. The GUI can read the semicolon-delimited text results, create `results.h5` when h5py is installed, and export plots.

`source_codes/fiss.eso` is operator source; the GUI does not compile or install it. The active Cast3M installation must already provide a compatible `FISS` operator.

## Repository layout

```text
.
├── dem_crack_mesher.py          # the one entry point (--help lists the commands)
├── dem_crack_mesher/
│   ├── cli.py                   # the commands of dem_crack_mesher.py
│   ├── app/
│   │   ├── castem_pipeline_gui_scientific.py   # Scientific Workbench
│   │   ├── castem_pipeline_gui_python_holes.py # Workbench backend: Python hole fills
│   │   ├── castem_pipeline_headless.py         # headless INI runner
│   │   ├── characterization_gui.py             # "Characterization" tab
│   │   └── lcl_gui.py                          # "LCL flow" tab and post-processing window
│   ├── surface/
│   │   ├── surface_generation.py     # CSV, DEAP, self-affine and planar surface sources
│   │   ├── deap_crack_surface.py     # DEAP fitting, MATLAB-compatible (provenance-hashed)
│   │   ├── matlab_floating_point.py  # MATLAB-compatible floating-point kernels
│   │   ├── matlab_lapack.py          # MATLAB-compatible pivoted QR
│   │   └── dataset_naming.py         # DEAP dataset metadata from CSV file names
│   ├── mesh/
│   │   ├── python_volume_mesher.py       # source-free HEXA8 mesher and exports
│   │   ├── python_hole_interpolation.py  # bulk inflated hole fills
│   │   ├── chamber_geometry.py           # inlet/outlet chamber values and validation
│   │   ├── mesh_frame.py                 # coordinate frame of the mesh outputs
│   │   ├── stl_export.py                 # STL from the boundary BDF files
│   │   └── bdf_compat.py                 # merged-BDF normalizations
│   ├── flow/
│   │   ├── lcl_flow.py          # local cubic law solver and result files
│   │   ├── lcl_postprocess.py   # LCL field maps, profiles and flow curve
│   │   ├── lcl_castem.py        # optional Cast3M backend of the LCL solver
│   │   ├── openfoam_export.py   # OpenFOAM polyMesh and case export
│   │   └── openfoam_runner.py   # run an exported case (through WSL on Windows)
│   ├── characterization/        # aperture, roughness, wavelet and flow statistics
│   ├── runtime/
│   │   └── platform_runtime.py  # Cast3M/OpenFOAM discovery and the WSL bridge
│   └── baseline/
│       ├── castem_pipeline_gui_t13.py   # unchanged baseline GUI
│       └── bpm_cfx.ico                  # unchanged GUI icon
├── source_codes/                # one integrated mesh source plus separate FISS sources
├── examples/
│   ├── input/                   # existing 50 × 50 CSV quartet
│   ├── output/                  # verified no-hole run artifacts
│   ├── scientific-run.ini       # complete headless configuration
│   ├── chambers/                # GUI/headless chamber example and validation
│   ├── python-only-chambers/    # source-free equivalent and exact comparison
│   ├── openfoam/                # mesh plus OpenFOAM case export
│   ├── lcl/                     # local cubic law flow and fields
│   ├── shaped-holes/            # circle/rectangle/triangle/polygon gallery
│   ├── surfaces/                # legacy/advanced fractal and constant examples
│   └── multiple-holes/          # verified two-hole configuration/output
├── docs/                        # guides by topic (index: docs/README.md), validation evidence
├── scripts/                     # setup, checks and figure tools (see scripts/README.md)
├── tests/                       # non-invasive structural/hash tests
└── .github/workflows/ci.yml
```

## Reproducibility checks

Verify the authoritative runtime files against the committed SHA-256 manifest:

```powershell
python scripts\verify_baseline.py
```

Run the non-invasive checks used by CI:

```powershell
python -m pip install -r requirements-dev.txt -c constraints-baseline.txt
python -m ruff check .
python -m compileall -q .
python -m pytest -q
```

These checks validate source preservation and Python syntax. They do not replace a licensed Cast3M execution or numerical validation.

With Cast3M installed, also run the optimized-hole integration example and the measured comparison:

```powershell
python scripts\run_python_holes_example.py --clean
python scripts\benchmark_hole_optimization.py --clean
```

### Rebuild documentation visuals

The visual tools are intentionally separate from the GUI runtime dependencies:

```powershell
python -m pip install -r requirements-visuals.txt -c constraints-baseline.txt
```

The workflow figure is rendered by PlantUML, which needs Java and Graphviz. Put `plantuml` on `PATH`, or set `PLANTUML_JAR` to the path of `plantuml.jar`, then:

```powershell
python scripts\render_workflow.py
```

On a Windows desktop, `python scripts\capture_scientific_ui.py` recreates the scientific-workbench screenshots and animated walkthrough with repository-relative paths. `python scripts\capture_demo.py` remains a compatibility alias for the same capture. After a successful Cast3M run, `python scripts\render_mesh.py` recreates the mesh preview from the real volume BDF. The multiple-hole guide provides its exact runner and render command.

## Limitations and known baseline behavior

- The immutable T13 implementation remains an intentionally unrefactored
  Windows baseline. The Workbench, headless runner, benchmark and example
  entry points route its unchanged behavior through the native platform
  adapter on Windows and Linux.
- The scientific bulk-hole path is additive. Its common rectilinear interpolation is vectorized; the robust bilinear-inversion fallback for curvilinear structured grids still searches cells per query point. Its `CQUAD4` fill is not numerically or node-for-node equivalent to the preserved Cast3M planar-arc/displacement construction.
- Generalized shapes are convex and center-star-shaped: circles, rectangles, equilateral triangles, and regular polygons. Arbitrary concave polygons, free-form splines, and user-supplied vertex lists are not yet supported.
- Non-circular holes require bulk-Python Cast3M mode or Python-only mode. The
  preserved T13 reference mode and preserved FISS path remain circle-only.
- Chambers attach only at global `Ymin` and `Ymax`. Their total height cell
  counts must be even and grading ratios must be at least one. They are
  available in Cast3M bulk-Python mode and in source-free Python-only mode.
- Cast3M and Gmsh are external applications and are not installed by
  `requirements.txt`; neither is resolved or started in Python-only mode.
- The scientific workbench validates matrix shape, finiteness, coordinate compatibility, and non-negative opening before execution; these structural checks do not establish physical consistency.
- The fractal generator supports directional exponents and roll-off wavelengths,
  Gaussian/uniform/Laplace/lognormal marginals, and independently rough walls.
  Rank mapping and minimum-aperture enforcement can shift the achieved spectrum,
  RMS, and wall correlation, so the generated target-versus-achieved metadata
  should be reviewed for each finite realization.
- Python-only HEXA8 Jacobian checks cover all eight 2 × 2 × 2 Gauss points.
  They do not replace skewness/orthogonality checks or validation in the
  target CFD solver.
- The integrated BDF merger imports `CQUAD4` boundary cards, assigns one `PSHELL` per surface file, and excludes the mean surface. It is not a general-purpose BDF merger.
- **FISS model parameters:** the patcher replaces only the first matching assignment in the template's Main Program. Because the supplied FISS template repeats material variables in multiple model blocks, some entered overrides can affect an earlier inactive block while the selected model retains a hard-coded value. This behavior is preserved and must be verified in the generated `.dgibi` before relying on a study.
- **Open completed mesh in Gmsh** controls only the external Gmsh viewer. Generated mesh DGIBI files always set `opti_visu=0`, so Cast3M does not open its internal `TRAC` visualization.
- FISS post-processing moves converted text files into a timestamped quarantine directory. Keep the original run directory if raw results matter.
- Solver meshes and flow results can grow from megabytes to many gigabytes. Generated outputs are ignored by default and should be archived outside Git unless deliberately reviewed.
- The standalone `source_codes/merge_surface_bdf.py` is retained for provenance but differs from the merger embedded in the GUI.

## Troubleshooting

**Python is installed but the setup script rejects it**

On Linux, `./scripts/setup_linux.sh --check-only` shows the Python it selects;
set `PYTHON_BIN` to choose another. On Windows, list every application
PowerShell can see:

```powershell
Get-Command python -CommandType Application -All | Select-Object Source
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\scripts\setup_windows.ps1 -CheckOnly
```

The current script tests each returned path separately, which handles a real
Python installation and a Microsoft Store alias appearing together. To test a
known installation explicitly, use for example
`-PythonExecutable 'C:\Python\python.exe'`. Alternatively, follow the
[Docker guide](docs/docker.md), which does not invoke host Python.

**Smart App Control: `DLL load failed` for h5py, or Cast3M never starts**

Windows 11 Smart App Control blocks unsigned native code that its cloud
service does not recognise; the verdict for a given file can change over time.
Check its state with
`(Get-ItemProperty HKLM:\SYSTEM\CurrentControlSet\Control\CI\Policy).VerifiedAndReputablePolicyState`
(`1` means on) and see the blocked files under Event Viewer > Applications and
Services Logs > Microsoft > Windows > CodeIntegrity > Operational (event 3077,
policy `VerifiedAndReputableDesktop`).

- **h5py.** The PyPI h5py wheels are unsigned, so `import h5py` can fail in a
  pip `.venv`. Use `conda env create -f environment-windows.yml`: the Anaconda
  `defaults` packages are signed and load normally.
- **Cast3M.** The Windows Cast3M executable is unsigned, and Smart App Control
  has no per-application exceptions. The Python-only meshing, LCL and OpenFOAM
  paths do not need Cast3M. To run Cast3M, either install a Linux Cast3M in a
  WSL 2 distribution, which the tool then uses automatically (see
  [Windows and WSL](docs/windows-wsl.md)), or turn Smart App Control off in
  Windows Security. Microsoft documents turning it off in Settings as a
  one-way change.

**Cast3M executable not found**

Set `CASTEM_PATH` to the launcher (`.bat`, `.cmd` or `.exe` on Windows, `castem25` on Linux) or its containing directory, add it to `PATH`, or enter a version matching the default Cast3M installation layout. On Linux, confirm with `command -v castem25`. For a Linux Cast3M in WSL, set `CASTEM_PATH=wsl:/path/to/castemNN` (see [Windows and WSL](docs/windows-wsl.md)).

**OpenFOAM was not found**

Install OpenFOAM natively on Linux, or in a WSL 2 distribution on Windows, and check it with `python dem_crack_mesher.py openfoam-run --check`; set `OPENFOAM_BASHRC` for an installation outside the standard folders. `wsl -l -v` must list a distribution: installing WSL alone is not enough (`wsl --install -d Ubuntu`).

**Gmsh executable not found**

Uncheck **View mesh in Gmsh**, or set `GMSH_PATH` to the executable or its directory. Mesh generation does not require Gmsh.

**Tkinter import error**

Install a Python distribution that includes Tcl/Tk. On Debian/Ubuntu this is normally `sudo apt install python3-tk`; the standard Windows Python installer includes it.

**Cast3M cannot find a CSV**

Confirm that all four CSV files use the canonical
`_tiN_crpaN_smfaN_numspN_opminN.csv` suffix and contain identical metadata.
The workbench derives the values from those names; they are not entered
separately in CSV mode. Existing legacy names ending at `_numspN.csv` remain
supported and use the unchanged `opmin = 1e-6` default.

**Cast3M reports STL error 808 / coincident nodes**

Use the Scientific Workbench or headless runner with `export_stl = true`. The
generated DGIBI comments out Cast3M's native `SORT 'STL'` block, then Python
converts the completed crack, hole, and enabled chamber boundary BDF files to
high-precision ASCII STL and omits only triangles that are already exactly
zero-area in the BDF.

**DEAP fitting cannot find its inputs**

The configured working directory must contain `deap_post.h5` and `deap_output.h5`. Add `input.boundary`, or provide all six `[surface] bounding_box` values. After cloning the large application examples, run `git lfs pull` before fitting cases 2–4.

**Constant surface has zero volume**

Set `constant_zmax` strictly greater than `constant_zmin`. A lower wall may be zero everywhere, but both walls cannot occupy the same Z plane when generating a volume mesh.

**HDF5 conversion is unavailable**

Install the full runtime requirements with `python -m pip install -r requirements.txt`; h5py is needed for that post-processing path. If h5py is installed but fails with `DLL load failed`, see the Smart App Control entry above.

**Unexpectedly large output**

Use a fresh work directory and start with conservative `nelem_x`, `nelem_y`, and `nelem_z` values. Do not add generated BDF, MED, STL, HDF5, or solver text trees to Git by default.

## Project status, provenance, and licensing

This release is a preservation point for future testing and refactoring. See [CHANGELOG.md](CHANGELOG.md), [the source audit](docs/source-audit.md), [CONTRIBUTING.md](CONTRIBUTING.md), and the [Code of Conduct](CODE_OF_CONDUCT.md).

The project is released under the [MIT License](LICENSE). The licence covers the code and documentation written for this repository; `source_codes/fiss.eso` is Cast3M operator source and remains under its original Cast3M/CEA terms, and Cast3M and Gmsh themselves are external dependencies distributed under their own licences.

Please report security concerns through the process in [SECURITY.md](SECURITY.md).
