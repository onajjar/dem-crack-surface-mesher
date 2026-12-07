# Single Cast3M mesh source

## Scope

The repository maintains one Cast3M source for crack-volume meshing:
`source_codes/castem_tool.dgibi`. Every run of the Cast3M workflow (formerly
T13, `mode = castem`) uses this same file. The Python mesher (`python_only`,
the reference) uses no Cast3M source and therefore does not create a second
DGIBI file. Python no longer generates hole fills for Cast3M; holes in the
Cast3M workflow are built by the DGIBI itself.

`source_codes/fuite_fissure.dgibi` is intentionally separate because it runs
the optional FISS flow calculation rather than the mesh converter.
`source_codes/fiss.eso` is operator source and is not a mesh program.

## Native chamber option

The complete chamber construction is implemented directly in
`castem_tool.dgibi`. Its Main Program contains:

```text
opti_chamb = 0 ;
```

- `0` follows the normal crack-only branch.
- `1` creates inlet and outlet chambers and exports their named volumes and
  boundaries.

The geometry and exports are guarded by native Cast3M conditions:

```text
SI (NON (EGA opti_chamb 0)) ;
    * chamber construction or chamber-only exports
FINSI ;
```

The source always exports `vo_export`: it refers to `vo_cr` when chambers are
disabled and `vo_all` when they are enabled. MED output and the optional
Cast3M visualization use the same selected volume.

## Python boundary in the Cast3M workflow

Python does not contain or inject Cast3M program text for chamber geometry. The
`dem_crack_mesher/mesh/chamber_geometry.py` module only:

1. validates dimensions, element counts, and grading ratios;
2. sets `opti_chamb` to `0` or `1`;
3. patches the eleven scalar assignments in the generated run copy; and
4. declares the expected BDF/STL filenames for output verification.

Source-free `python_only` is the separate reference backend:
`dem_crack_mesher/mesh/python_volume_mesher.py` consumes the same validated chamber values and
constructs equivalent HEXA8 topology without reading, patching, or executing
the DGIBI file. This separation preserves the single-source rule for every
Cast3M run while allowing meshing without Cast3M. See
[`python-only-meshing.md`](python-only-meshing.md).

## Reproducible commands

Validate the complete chamber configuration without starting Cast3M:

```powershell
python.exe .\dem_crack_mesher.py --headless `
  .\examples\chambers\run.ini --validate-only
```

Generate the chamber mesh:

```powershell
python.exe .\dem_crack_mesher.py --headless `
  .\examples\chambers\run.ini
```

Run the ordinary chamber-disabled example:

```powershell
python.exe .\dem_crack_mesher.py --headless `
  .\examples\scientific-run.ini
```

Both of these INI files use `mode = python_only` and run the Python mesher.
Chamber behavior is controlled by `[chambers] enabled`. The Cast3M workflow
(`mode = castem`) is used by `examples/deap/1_simple/run.ini` and
`examples/deap/4_brazilian/run.ini`, whose crack walls touch.

The source-free case intentionally omits the template:

```powershell
python.exe .\dem_crack_mesher.py --headless `
  .\examples\python-only-chambers\run.ini
```

## Integrity and verification

The mesh source was intentionally extended to satisfy the native-source
requirement; its earlier byte-preserved version remains available in Git
history. `BASELINE_SHA256SUMS` now records the authoritative current runtime
digest. Run:

```powershell
python.exe .\scripts\verify_baseline.py
python.exe -m pytest
python.exe -m ruff check .
```

The chamber tests assert that:

- the repository has one `castem_tool*.dgibi` file;
- Cast3M owns the chamber `VOLU` construction and guarded exports;
- Python does not inject chamber construction/export program strings into
  Cast3M;
- enabled and disabled configurations patch `opti_chamb` to `1` and `0`; and
- every named chamber boundary remains part of the expected output manifest.
