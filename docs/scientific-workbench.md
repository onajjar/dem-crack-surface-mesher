# Scientific Workbench

`python dem_crack_mesher.py` opens the Scientific Workbench
(`dem_crack_mesher/app/castem_pipeline_gui_scientific.py`), the single launcher
for the enhanced workflow. It adds a clearer scientific interface, accelerated bulk-hole
implementation, and optional inlet/outlet chambers without editing the
immutable T13 GUI. It now also includes a complete source-free Python HEXA8
backend. The existing Cast3M chamber algorithm remains integrated in the
single authoritative Cast3M mesh source behind `opti_chamb`; Python-only mode
constructs an independently validated equivalent without reading that source.

Run it without arguments for the interactive workbench, or pass `--headless CONFIG` to execute the same scientific pipeline from an INI file without creating a Tk window.

The animated walkthrough and workbench screenshots can be recaptured from the
real interface with `python scripts\capture_scientific_ui.py`; the three
characterization stills use `python scripts\capture_characterization_ui.py`.
Published path fields are converted to repository-relative values before
capture.

## Workflow

1. Open the workbench and select **Load documented example**, **Python-only
   chamber example**, **DEAP fitting example**, **Fractal example**, or
   **Planar example**; alternatively select
   a dedicated working directory and define the source manually. The initial
   Python-only backend does not use a DGIBI template or Cast3M version. The
   DEAP action loads the bundled `1_simple` raw-HDF5 case and its validated fit
   parameters; the fractal action loads the directional lognormal
   independent-wall example.
2. Choose **CSV files**, **Fit DEAP results (Python)**, **Synthetic fractal**,
   or **Constant Z planes**. The five dataset naming fields are editable only
   for DEAP fitting. CSV mode derives and cross-checks them from the four
   filenames and displays them read-only; generated modes keep the established
   disabled defaults.
3. Use **Validate inputs** to check matrices or generated parameters, wall ordering, and hole topology.
4. Optionally enable **Perform advanced crack characterization before
   meshing**, or open the embedded **Characterization** tab for a characterize-only
   run, synthetic generation, report export, or characterization followed
   directly by meshing.
5. Use **Preview surface & holes** to inspect the XY topology together with the real lower and upper three-dimensional walls before a run.
6. In **Mesh & holes**, keep the default Python-only mode or choose another:
   - **Original T13 hole workflow — reference** preserves the original Cast3M construction, interpolation, and displacement behavior.
   - **Bulk Python hole mesh — fast + inflated** vectorizes the common interpolation path, writes complete lower/upper/mean `CQUAD4` fill meshes, and lets Cast3M read them with `LIRE 'NAS'`.
   - **Python-only HEXA8 — no DGIBI, Cast3M, or Gmsh** builds the complete
     volume and every named boundary directly in Python.
   In Python-only mode, the Cast3M DGIBI entry, its Browse button, the launcher
   version, and Gmsh are disabled. Selecting either Cast3M mode enables them.
7. Optionally enable the inlet/outlet chambers in the same tab. Set one shared
   height, separate lengths, separate height/length cell counts, and separate
   grading ratios for each end.
8. Set `num_el_fill` for the radial cell count and `re_fact_hole` for the outermost-to-hole-adjacent width ratio.
9. In **Run & results**, validate again and launch the selected backend. Both
   Cast3M and Python-only work run without blocking the interface.
10. Use **Open generated mesh in Gmsh** to inspect the exact combined or volume
    BDF when Gmsh is installed. Python-only mode disables automatic Gmsh
    launching, does not require Gmsh, and writes `python_mesh_preview.png`
    automatically; the manual inspection button remains available.

The previous entry point, `dem_crack_mesher/app/castem_pipeline_gui_python_holes.py`,
now holds the Workbench's Python hole-fill backend; running it opens this workbench.

Changing a tracked path or parameter marks the validation state as stale. Mesh
and FISS launches are mutually exclusive, and both buttons remain disabled
until the active process finishes. Before a mesh run, prior fixed-name
artifacts in the selected directory are moved to `_previous_mesh_runs`; after
completion, the workbench checks the expected volume and surface files before
declaring the run verified.

## Advanced characterization

The embedded characterization tab consumes the active `SurfaceGrid`; it
does not reload or reinterpret a parallel copy of the crack. Its tabs separate
automatic analysis, optional statistically representative surface synthesis,
and exports. Ordinary characterization has no scientific input fields: both
apertures, both X/Y directions, both Hurst methods, and all other supported
metrics are always evaluated. The same run creates additive multiscale wavelet
surfaces for both walls, the mid-surface, and both aperture definitions. It
supports synthetic-settings save/load, input
validation, progress, cancellation, characterize-only, and
characterize-then-mesh operation. Work runs in a background Python thread and
passes progress through a queue, keeping Tk responsive.

All characterization tables, reports, figures, and optional synthetic
realizations are written automatically to
`<selected working directory>/characterization`. The results path is read-only
in the Characterization tab and updates whenever the working directory changes,
so characterization artifacts cannot accidentally be written to the repository
root or another stale location.

The automatic policy evaluates global-Z and local-normal opening, X/Y
path-equivalent aperture, X/Y lower/upper/mid geometrical tortuosity, and X/Y
structure-function plus profile-PSD Hurst fits. Z is not requested for this
height-field surface representation. Editable parameters appear only under
**Synthetic surface**, which includes three documented presets.

Wavelet results are automatic and require no inputs. They are stored below
`characterization/wavelet_decomposition`, with one subfolder per field and
full-resolution coarse/detail surfaces whose verified sum reconstructs the
input field.

Reports distinguish arithmetic aperture, global cubic mean, projected-area
cubic mean, path-equivalent hydraulic aperture, geometrical tortuosity, and
quantities requiring CFD validation. See
[`crack_characterization.md`](crack_characterization.md) for formulas and
[`synthetic_crack_generation.md`](synthetic_crack_generation.md) for the
spectral generator. The
[`automatic analysis guide`](../examples/characterization/AUTOMATIC_ANALYSIS_GUIDE.md)
maps every calculation, output, example, and synthetic-only input.

![Automatic parameter-free characterization](assets/advanced-crack-characterization.png)

![Synthetic-only controls and documented preset](assets/advanced-crack-characterization-synthetic.png)

![Read-only results folder inside the selected working directory](assets/advanced-crack-characterization-results.png)

When **Export STL surfaces** is selected, the generated DGIBI source in
Cast3M mode comments out the native STL block. After the selected backend has
successfully written the boundary BDF files, Python exports the lower, upper,
mean, side, and hole surfaces as high-precision ASCII STL. It reports and
omits only exactly zero-area BDF triangles, avoiding Cast3M error 808 and
binary-STL precision loss.

Chamber mode extends the same conversion to every named inlet and outlet
boundary.

## Chamber controls

The chamber checkbox and all eleven values are embedded in **Mesh & holes**;
no second window or second Python launcher is used. Disabled chamber fields are
retained but inactive. In bulk-Python Cast3M mode, enabling the option patches
`opti_chamb=1` and the eleven scalar chamber values in the one maintained
`source_codes/castem_tool.dgibi`; that source owns the guarded geometry and
named exports. In Python-only mode, the same controls feed the source-free
topology builder, and neither the template nor Cast3M is resolved. Disabling
the option produces an ordinary crack-only volume in both modes.

`Hch` is the common inlet/outlet height. `Lin` and `Lout` are the lengths in
the negative and positive global-Y directions. `Nhin`/`Nhout` are total
height counts and must be even; `Nlin`/`Nlout` are length counts.
`Rhin`/`Rhout` and `Rlin`/`Rlout` are end-specific grading ratios. Ratios of
one are uniform; larger ratios keep the smallest cells next to the crack and
grow them toward the remote boundaries.

The **Python-only chamber example** button fills the previously validated values
(`Hch=Lin=Lout=0.20`, ten cells and ratio five in each chamber direction,
`2 x 2 x 30` crack refinement, and 15 hole radial cells). It uses the same
documented CSV quartet and two circular holes. See the
[source-free headless counterpart](../examples/python-only-chambers/run.ini),
[exact comparison](../examples/python-only-chambers/validation-summary.json),
and [algorithm report](python-only-meshing.md). The retained Cast3M chamber
case remains in [`examples/chambers`](../examples/chambers/README.md).

![Embedded inlet and outlet chamber controls](assets/scientific-workbench-chambers.png)

## OpenFOAM export

The **OpenFOAM case export** card on the Mesh tab writes an OpenFOAM case after
every successful mesh run, for all three backends. It sets the solver
(`simpleFoam`, `rhoSimpleFoam` or mesh only), the distribution (OpenFOAM.com or
OpenFOAM.org), the cell split, the case folder, the absolute inlet and outlet
pressures, the temperature, the iteration count and the length scale to
metres. Invalid values stop the run before meshing. The python_only backend
exports from memory; Cast3M runs are exported from their BDF files in a
background thread. A failed export is reported and leaves the mesh in place.
See the [OpenFOAM export guide](openfoam-export.md).

The **LCL flow** tab solves the local cubic law on the surface selected in
tab 1, without a 3D mesh. It sets the plane of the permeability tensor
(inclined or projected), the opening (wall-normal or vertical), the
modification factor `eta` (constant, power law, expression or table, with a
live preview over the opening histogram), the fluid, the pressures, the
temperatures, the flow direction, the refinement and the solver (built-in, or
Cast3M when its launcher is found). **Run LCL simulation** works in a
background thread; **Post-process results** opens the pressure, temperature and
velocity fields, the profiles along the flow and the flow curve. See the
[LCL guide](lcl-flow.md).

## Generated surfaces

DEAP mode reconstructs the selected connected crack component from
`deap_post.h5` and `deap_output.h5`, then evaluates both faces with the
MATLAB-compatible two-dimensional quadratic LOESS port. The naming metadata
fields supply time step, component, span, grid resolution, and opening
threshold. Select the crack-plane orientation and displacement magnification;
provide a six-value bounding box only when `input.boundary` is absent. The fit
writes its four matrices and `deap-fit-report.json` under
`_generated_surface_inputs` before entering the selected mesh backend.

The fractal mode implements directional self-affine spectral synthesis. Enter
X/Y Hurst exponents `Hx`, `Hy` or graph dimensions `Dx`, `Dy`; the interface
displays their `D = 3 - H` counterparts. Optional X/Y roll-off wavelengths,
Gaussian/uniform/Laplace/lognormal height marginals, separate lower/upper wall
RMS values, and a wall-correlation coefficient control the two realizations.
Correlation `0` produces independently rough walls and a variable aperture;
correlation `1` with equal settings retains the legacy parallel-wall model. A
strictly positive minimum aperture prevents wall intersections, and the
headless report records target and achieved statistics.

Constant mode creates two planar grids. It supports a lower surface fixed at
`z = 0`, as in the documented example, but requires a strictly higher upper
surface for non-zero volume. During execution all generated modes write four
runtime CSV matrices and then use the same selected hole/mesh backend as
imported CSV data. FISS remains a separate Cast3M path.

![Dynamic fractal-source controls in the real workbench](assets/scientific-surface-fractal.png)

See the [DEAP fitting guide](deap-surface-fitting.md), [four DEAP application examples](../examples/deap/README.md), and [generated surface examples](../examples/surfaces/README.md) for complete GUI-free configurations and verification evidence.

## Inflation behavior

The bulk mode constructs every radial ring explicitly before writing the BDF. The live normalized profile in the hole panel previews those cell edges. With `num_el_fill=5` and `re_fact_hole=5`, it produces five cells whose widths grow geometrically away from the hole, with a measured outermost/hole-adjacent ratio of `4.99999988` after Cast3M import in the documented test.

Angular subdivisions follow `nelem_x` and `nelem_y` edge by edge. For example, refinement 2 produces 64 square-interface edges and 64 circular edges per hole; it does not leave a 32-to-64 hanging-node transition.

Each row offers `circle`, `rectangle`, `triangle`, or `regular_polygon`. Its
visible fields change to radius; width/height/rotation; side length/rotation;
or sides/circumradius/rotation. **Load all shape examples** populates one
validated example of each. Polygonal shapes require bulk-Python Cast3M mode or
Python-only mode; reference mode and FISS remain circle-only.

See [Bulk inflated hole meshing](python-hole-interpolation.md) for the algorithm and [Provisional verification](provisional-verification.md) for the real integration, orientation, and timing evidence.

## FISS

The **FISS flow** tab retains the same configured input variables and invokes the baseline FISS execution/post-processing methods. It is separated from the primary mesh workflow because it is a second Cast3M calculation, not a mesh-export option.

## Mesh comparison

The **Open mesh comparison** action opens the refinement-2 conformality comparison at `docs/assets/mesh-comparison-r2-conformal.png` when it exists. Recreate it only from independent real reference and scientific BDF outputs:

```powershell
python scripts\benchmark_hole_optimization.py --clean
python -m pip install -r requirements-visuals.txt -c constraints-baseline.txt
python scripts\render_hole_mesh_comparison.py --refinement 2 --output docs\assets\mesh-comparison-r2-conformal.png
```

To retain the already verified reference cases and rerun only the scientific cases:

```powershell
python scripts\benchmark_hole_optimization.py --reuse-baseline
python scripts\render_hole_mesh_comparison.py --refinement 2 --output docs\assets\mesh-comparison-r2-conformal.png
```

The renderer reports exported BDF cell counts and visual geometry. It does not certify numerical equivalence, physical correctness, CFD compatibility, or general mesh quality.
