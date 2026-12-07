# Baseline examples

`input/` contains an existing four-file input quartet from the supplied project. The files are copied byte-for-byte, contain only headerless comma-delimited numeric matrices, and are included to exercise the unchanged Cast3M workflow (formerly T13).

All example INI files use `mode = python_only` (the Python mesher, the reference), except `deap/1_simple/run.ini` and `deap/4_brazilian/run.ini`. Their crack walls touch, which the Python mesher cannot mesh, so they use `mode = castem` (the Cast3M workflow). Both have holes disabled and run exactly the same Cast3M path as before. Chambers and non-circular hole shapes need `mode = python_only`. They are not synthetic, and no scientific provenance or validation claim is attached to them.

| Scenario | Holes | Verified artifacts |
|---|---:|---|
| [Baseline run](#run-it-through-the-gui) | 0 | `output/` |
| [Multiple-hole run](multiple-holes/README.md) | 2 | `multiple-holes/output/` |
| [Generated surfaces](surfaces/README.md) | 2 | ignored real runs under `_runtime/` |
| [Raw DEAP applications](deap/README.md) | 0 | raw HDF5 + MATLAB reference CSVs |
| [Minimal Docker run](docker/README.md) | 0 | ignored generated files under `container-output/` |
| [OpenFOAM case export](openfoam/README.md) | 2 | ignored mesh and OpenFOAM case under `_runtime/` |
| [Local cubic law flow](lcl/README.md) | 0 | ignored fields and figures under `_runtime/` |

## Shared input summary

All four matrices are `50 × 50`.

| File | Role | SHA-256 |
|---|---|---|
| `xrange_ti60_crpa1_smfa5_numsp50_opmin1.csv` | x-coordinate grid, range −0.6 to 0.6 | `e921f1c90d704df8e981ccb85a75b2ac2a50ec742a193341064cc1e3d04c7a09` |
| `yrange_ti60_crpa1_smfa5_numsp50_opmin1.csv` | y-coordinate grid, range −0.45 to 0.45 | `89f2f63aa4707b761582a4a15ff8709071ebcec87332ee27ac2437c837f9a682` |
| `zfit_zmax_ti60_crpa1_smfa5_numsp50_opmin1.csv` | upper z surface | `cb2fb2db6d2d8e6af00da6f34a98cb521a3e23c4b9fda6ecba0022f9c36c55c5` |
| `zfit_zmin_ti60_crpa1_smfa5_numsp50_opmin1.csv` | lower z surface | `6b38423281dad212107b29630271760169b49610f43ba30f0cf9b33c4c6417b4` |

For this quartet, `zfit_zmax - zfit_zmin` is positive at every grid point and ranges from approximately `6.05e-6` to `3.18e-4` in the input coordinate units. This is a structural observation only, not a physical acceptance criterion.

## Run it through the GUI

Start from the repository root:

```powershell
python dem_crack_mesher.py castem-gui
```

The Cast3M workflow (`castem-gui`; the old `baseline-gui` name still works) is the original Windows program. On Linux, use
the Workbench (`./scripts/run_linux.sh` or `python3 dem_crack_mesher.py`),
which routes its unchanged numerical behavior through the native Cast3M and
desktop adapters.

Use these selections:

| GUI field | Value |
|---|---|
| DGIBI template | `source_codes\castem_tool.dgibi` |
| Working directory | a new directory outside tracked source, or `runs\baseline-example` |
| Cast3M version | `25` |
| `xrange` CSV | `examples\input\xrange_ti60_crpa1_smfa5_numsp50_opmin1.csv` |
| `yrange` CSV | `examples\input\yrange_ti60_crpa1_smfa5_numsp50_opmin1.csv` |
| `zfit_zmax` CSV | `examples\input\zfit_zmax_ti60_crpa1_smfa5_numsp50_opmin1.csv` |
| `zfit_zmin` CSV | `examples\input\zfit_zmin_ti60_crpa1_smfa5_numsp50_opmin1.csv` |

Use the matching naming parameters:

```text
re_ti      = 60
re_crpa    = 1
re_smfa    = 0.05
re_numspa  = 50
re_opmin   = 1e-6
```

For a first execution, use `nelem_x=1`, `nelem_y=1`, `nelem_z=1`, leave holes disabled, and leave MED/STL exports disabled. Uncheck **View mesh in Gmsh** if you want the solver to finish without launching another application. **Merge BDFs** may remain enabled.

Select **Run converter**. A successful run generates the canonical CSV copies, a patched DGIBI file, volume/boundary BDF files, and—when enabled—a combined BDF. Exact output names are documented in the main [README](../README.md#mesh-outputs).

## Output policy

The `output/` directory contains the generated DGIBI, a 2.74 MB combined BDF, and a sanitized run report selected from the real baseline execution. Separate meshes and solver traces are intentionally excluded because they duplicate the combined artifact, can be large, and may contain machine-specific paths. Re-run Cast3M locally, then compare the recorded parameters, card counts, file sizes, and checksums.

The recorded process returned `0` and Cast3M stopped at error level `0`, but the solver also emitted an `IEEE_INVALID_FLAG` notice. Treat the output as execution evidence only; no mesh-quality, numerical, or downstream CFD-import validation was performed.

Cast3M and a compatible `FISS` operator are external requirements. If they are unavailable, the GUI and static tests can still be launched, but mesh/flow results must not be inferred or fabricated.

## Run the documented multiple-hole example

From repo root, run:

```powershell
python scripts\run_multiple_holes_example.py
```

If `_runtime\multiple-holes-output` already exists from a prior run, rerun with:

```powershell
python scripts\run_multiple_holes_example.py --clean
```

The [shape gallery](shaped-holes/README.md) provides runnable circle, rectangle, triangle, and regular-polygon examples in one INI file.

## Run generated surface examples

The [`surfaces`](surfaces/README.md) directory contains complete configurations for a self-affine surface entered as `H = 0.8`, the equivalent `D = 2.2`, and constant planes with a lower wall at `z = 0`. Each configuration generates the canonical four matrices and continues through the same hole and Cast3M workflow:

```powershell
python dem_crack_mesher.py --headless examples\surfaces\fractal-hurst.ini
python dem_crack_mesher.py --headless examples\surfaces\fractal-advanced.ini
python dem_crack_mesher.py --headless examples\surfaces\constant-planes.ini
```

## Run advanced characterization examples

Five deterministic planar, anisotropic, bottleneck, synthetic-from-measured,
and all-options synthetic examples are documented in
[`examples/characterization`](characterization/README.md).
Generate their mesh-compatible CSV surfaces, full metric exports, validation
reports, and publication figures with:

```powershell
python examples\characterization\run_examples.py
```

For a headless application run, set `operation = characterize` or
`operation = characterize_and_mesh` and enable the documented
`[characterization]` section in `scientific-run.ini`.

For the embedded Characterization tab, no aperture definition, direction,
tortuosity method, or Hurst method is selected: the complete X/Y analysis runs
automatically. See the
[automatic-analysis guide](characterization/AUTOMATIC_ANALYSIS_GUIDE.md) for
the output map and the synthetic-only input definitions.

## Run without the GUI

[`scientific-run.ini`](scientific-run.ini) contains the complete documented two-hole configuration, including mesh, export, merge, Gmsh, and FISS options. Validate or execute it from the repository root:

```powershell
python dem_crack_mesher.py --headless examples\scientific-run.ini --validate-only
python dem_crack_mesher.py --headless examples\scientific-run.ini
```

Relative paths are interpreted from the INI file. Edit `operation = mesh` to `fiss` or `both` when the optional FISS calculation is required.

## Run the inlet/outlet chamber example

The same chamber preset available in the Scientific Workbench has a portable
headless configuration:

```powershell
python dem_crack_mesher.py --headless examples\chambers\run.ini --validate-only
python dem_crack_mesher.py --headless examples\chambers\run.ini
```

It uses `mode = python_only` and records every chamber
parameter in `headless-run-report.json`. See the [chamber
guide](chambers/README.md) for the reviewed mesh and grading checks, which come
from the former bulk-holes mode.

## Run the source-free chamber example

The source-free case needs no DGIBI path, Cast3M executable, or
Gmsh executable:

```powershell
python.exe .\dem_crack_mesher.py --headless `
  .\examples\python-only-chambers\run.ini --validate-only
python.exe .\dem_crack_mesher.py --headless `
  .\examples\python-only-chambers\run.ini
```

It preserves the `2 x 2 x 30` crack controls, two conformal holes, all chamber
counts and grading ratios, BDF/STL/merge exports, and creates an automatic PNG
preview. The [example report](python-only-chambers/README.md) links the exact
numbering-independent comparison with the reviewed Cast3M mesh and the
measured timing.

## Run a raw DEAP application

Each [`deap`](deap/README.md) case keeps its discrete-simulation HDF5 files in
the configured working directory. Choose the Python fit or existing CSVs per
run:

```powershell
python dem_crack_mesher.py --headless examples\deap\1_simple\run.ini --surface-mode deap --validate-only
python dem_crack_mesher.py --headless examples\deap\1_simple\run.ini --surface-mode csv --validate-only
```
