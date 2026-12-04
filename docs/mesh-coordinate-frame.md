# Mesh coordinate frame

## Why there are two frames

The DEAP fit reorients the crack before fitting: it takes the DEAP node
coordinates column by column so that the crack plane becomes `x-y` and the
opening direction becomes `z` (`deap_crack_surface._oriented_columns`). The
generated CSV matrices and every internal mesher step work in this **fitted
frame**.

| Fit orientation | DEAP columns used as fitted `x, y, z` | Fitted `x, y, z` written as DEAP |
|---|---|---|
| `XY` | `X, Y, Z` | `X, Y, Z` (identity) |
| `YZ` | `Y, Z, X` | `Y, Z, X` |
| `ZX` (default) | `Z, X, Y` | `Z, X, Y` |

Each mapping is a cyclic axis permutation (determinant +1): cell volumes, face
orientation and element connectivity are unchanged, and the permuted
coordinates are the same digits in other fields.

## What is delivered

`[mesh] output_frame = deap` (the default) writes the delivered meshes in the
original DEAP axes, so the crack lies in the plane it had in the DEAP model:

- every `castem_mesh*.bdf` and `combined_*.bdf`: the GRID coordinates are
  permuted textually (large, small and free field), exactly, without
  reformatting. A first-line comment records the frame:

  ```
  $ dem-crack-surface-mesher frame: DEAP ZX (fitted x,y,z -> DEAP Z,X,Y)
  ```

- `castem_mesh*.stl` (ASCII or binary) and `castem_mesh_v.med`;
- the OpenFOAM `constant/polyMesh/points`. The case is still built in the fitted
  frame (the column detection and the flow direction need the opening along
  `z`), and only the written points are permuted. `flow_direction` keeps
  referring to the fitted axes.

`mesh_frame.json` in the run directory records the orientation and the
converted files; running the conversion twice changes nothing (the BDF comment
and the recorded file stamps are checked).

Boundary names are not renamed: `surf_xmin`, `surf_xmax`, `surf_ymin`,
`surf_ymax`, `surf_min`/`surf_max` (lower and upper crack walls) and the
OpenFOAM `inlet`, `outlet`, `sideWalls`, `lowerWall` and `upperWall` patches
keep their **fitted-frame** meaning. With the default `ZX` orientation, for
example, `surf_xmin` (fitted `x` minimum) is the face at the DEAP `Z` minimum,
and `surf_ymin` the face at the DEAP `X` minimum; use the table above to
translate.

`output_frame = fitted` keeps the fitting frame (crack plane `x-y`, opening `z`).
Fractal and constant generated surfaces have no DEAP frame and are always
written in the fitted frame.

## Orientation

`[mesh] output_orientation` sets the fit orientation; when empty, the runner
uses `[surface] orientation` (the value the `deap` mode fits with), then `ZX`.
In `csv` mode, give the orientation the CSV matrices were fitted with. The
Scientific Workbench has the same choice under **Outputs and solver mode →
Mesh coordinates**.

## Reading DEAP-frame files

`dem_crack_mesher/flow/openfoam_export.py` reads the frame comment and converts tagged BDFs back to
the fitted frame internally, so a DEAP-frame run directory or merged BDF can be
exported again:

```bash
python3 dem_crack_mesher.py openfoam-export combined_mesh.bdf                    # keeps the frame of the file
python3 dem_crack_mesher.py openfoam-export combined_mesh.bdf --output-frame fitted
python3 dem_crack_mesher.py openfoam-export combined_mesh.bdf --output-frame ZX  # an untagged fitted file -> DEAP ZX
```

To convert existing files, use the module directly:

```python
from dem_crack_mesher.mesh.mesh_frame import rewrite_bdf, apply_output_frame
rewrite_bdf("combined_ti50_....bdf", "ZX")   # one BDF, in place
rewrite_bdf("combined_ti50_....bdf", None)   # back to the fitted frame
apply_output_frame("run_directory", "ZX")    # all BDF/STL/MED outputs of a run
```
