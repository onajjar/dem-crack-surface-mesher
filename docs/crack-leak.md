# From a crack to its leak

## Purpose

`crack-leak` computes the air leak through a simulated crack in one command: the
mass flow, the largest Mach and Reynolds numbers, whether the flow is choked, and
the pressure, mass flux and Mach number on every face of the crack. It works at low
pressure and at several bar. It writes no volume mesh, starts no external solver and
opens no window.

| File | Role |
|---|---|
| `dem_crack_mesher/flow/crack_leak.py` | the command: input, output files, screen summary |
| `dem_crack_mesher/flow/crack_network.py`, `crack_network_tools.py` | the crack as faces with a gap; refinement, round holes |
| `dem_crack_mesher/surface/deap_crack_network.py` | raw broken faces of a DEAP file; reopening of sealed edges |
| `dem_crack_mesher/flow/crack_gap3d.py` | the 3D solver: one sheet, the gas resolved across the gap |
| `dem_crack_mesher/flow/crack_network_flow.py` | the network solver: any crack, the gas averaged across the gap |

The command is an addition. The surface fit, the LCL solver, the meshers and the
OpenFOAM export keep their defaults and results.

## Use

```bash
# raw DEAP results: every broken face, with branches and contact
python3 dem_crack_mesher.py crack-leak --deap examples/deap/1_simple/results --step 10 \
    --direction +y --inlet-pressure 111325,201325,501325 --output leak

# a fitted or synthetic surface: x, y, zmin, zmax
python3 dem_crack_mesher.py crack-leak x.csv y.csv zmin.csv zmax.csv --output leak
```

On Windows, call `python.exe .\dem_crack_mesher.py crack-leak` with the same arguments.

| Option | Default | Meaning |
|---|---|---|
| `--deap DIR --step N` | | DEAP results folder and time step, instead of the four CSV files |
| `--orientation` | `XY` | crack plane of the DEAP case (`XY`, `YZ`, `ZX`), as in the surface fit |
| `--bounding-box` | `input.boundary` | specimen limits `Xmin Xmax Ymin Ymax Zmin Zmax` (m) |
| `--direction` | `+y` | from inlet to outlet: `+x`, `-x`, `+y`, `-y`; with `--deap` also `+z`, `-z` |
| `--inlet-pressure` | `501325` | absolute, Pa: value, list `a,b,c` or range `start:stop:step` |
| `--outlet-pressure` | `101325` | absolute, Pa |
| `--temperature`, `--viscosity` | `298.15`, `1.831e-5` | K, Pa s |
| `--no-bend-losses` | losses on | leaves out the pressure loss at folds, in both solvers |
| `--solver` | `auto` | `3d`, `network` or `auto`, see [Which solver](#which-solver) |
| `--inlet` | `static` | where the inlet pressure acts: `static` in the inlet section, `reservoir` in still gas in front of it |
| `--hole X Y R [closed\|P]` | none | round hole through the crack, metres; `closed` lets no gas in or out, `P` is an absolute pressure in Pa; may be repeated |
| `--repair-sealed-edges` | off | see below |
| `--refinement` | `1` | splits every face into `N x N` (with `3d` on top of its own 2 to 4 cells along the flow); the gap still varies linearly inside a face |
| `--fields` | `vtu` | per-face files: `vtu` (ParaView), `csv`, `both` or `none` |
| `--output` | `crack_leak_results` | earlier results in the folder move to `_previous_leak_runs/` |

The exit code is 0 when every pressure converged, 1 when at least one did not and 2
for wrong input.

## Which solver

| `--solver` | Solver |
|---|---|
| `3d` | Resolves the gas in 20 layers across the gap. Takes one sheet on a grid: the four CSV files, without holes. For any other crack it stops with the reason. |
| `network` | Averages the gas across the gap. Takes every crack: raw DEAP faces, branches, holes. |
| `auto` | `3d` for a single sheet, `network` for all others. |

The screen, `solver` in the JSON file and every pressure name the solver that was used
and why. When the 3D solver fails or does not converge, the network solver gives the
result of that pressure, with a warning. This can happen on very rough sheets at a high
Reynolds number. With `auto`, the network solver also takes over when the 3D solver finds no
open path but the network solver does. The 3D solver counts gaps below 1 um as
closed, the network solver gaps below 0.001 um.

Inlet and outlet mean the same in both solvers. With `static`, the inlet pressure is the
static pressure in the inlet section, as a fixed-pressure patch in a CFD run. With
`reservoir`, it is the pressure of still gas in front of the crack, which speeds up into
the crack without loss (loss coefficient 0: `entrance_loss=0`, 3D `inlet="reservoir"`).
At the outlet the speed of the leaving gas is lost (loss coefficient 1: `exit_loss=1`).
On `examples/deap/4_brazilian` at 4 bar over, `reservoir` gives 2.4 % less than `static`.

## Outputs

| File | Content |
|---|---|
| `leak_summary.json` | input, geometry, solver, inlet condition, holes, reopened lines, warnings and one block per pressure |
| `leak_faces_0001.vtu`, ... | one file per pressure, in the order given: gap, pressure, mass flux vector, Mach and Reynolds number of every face |
| `leak_faces_0001.csv`, ... | the same as a table, with the face centres and areas |

The Reynolds number is `2 m' / mu`, with `m'` the local mass flow per width (kg/s/m);
the summary gives its largest value. The Mach number is the mean speed
over the speed of sound in the gas, which cools as it speeds up; choking limits it to 1
within 2 % (`mach_limit`, network solver only). Pressure is empty on faces that carry no
gas. Both solvers write the same fields on the same faces.

Choking, for every pressure:

| Field | Meaning |
|---|---|
| `choked` | true when the leak no longer follows the outlet pressure; with the 3D solver, when at least 99 % of the gas passes a section at the speed of sound |
| `choked_where` | `inside`, `outlet`, `inside and outlet`, or empty |
| `choked_share` | share of the leak that passes such a section, 0 to 1 |
| `choked_inside_share`, `choked_outlet_fraction` | the same for sections inside the crack and at the outlet |

The network solver finds choking inside the crack but not always the share of the gas
that it holds back; the share is then `null`. The screen shows `yes`, `partly` or `no` with
the place (`both` for inside and outlet). The `.vtu` files hold the three shares as field
data: `choked_share`, `choked_inside_share`, `choked_outlet_share`.

The last column of the screen table, `solution` in the JSON file, says what was solved:

| `solution` | Meaning |
|---|---|
| `complete` | all terms of the equations below are in the result |
| `incomplete` | only a share (`turning_share`) of the turning term could be included (network solver only); the warning gives the size of the error when it can be estimated |
| `not converged` | no result; the screen shows no number |
| `no open path` | contact or a closed edge separates inlet and outlet; the leak is zero |

## Sealed edges

The surface fit gives zero opening to every grid point outside the displaced crack
points. When the crack faces have moved a little off the edge of the grid, a whole
edge row or column is closed although the crack is open there. In
`examples/deap/1_simple` this closes row 1 and column 1, and the leak becomes zero.

`crack-leak` reports such lines and leaves them closed. `--repair-sealed-edges` gives
a row or column the opening of its neighbour when it is the outermost one and all its
points are closed, and lists each reopened line. Partly closed lines, contact inside
the crack and closed borders two or more lines wide stay as they are. Four CSV files
cannot prove that the walls were apart at the edge: compare with `--deap`, which uses
the raw faces and has no such edge.

## What is solved, what is a correlation

**3D solver.** Solved in layers across the gap: mass, momentum and energy of a thin gas
layer between walls at the given temperature, with one pressure across the gap, and
choking at the outlet and at narrow sections inside the crack. Behind such a section the
flow is taken as subsonic, as behind a shock; the leak does not depend on this, the
pressure just behind the section does. Taken from a published correlation: the eddy
viscosity above a Reynolds number of 2300 (Cess 1958). The gas is then turbulent and the
result carries a warning.

**Network solver.** Solved on the crack surface, with the gas averaged across the gap:
conservation of mass, also through folds, branches and around holes; the momentum balance of an
ideal gas, with its acceleration and with the turning of the flow; choking at the
narrowest section or at the outlet.

Computed beforehand and used as a table: the energy balance. The walls keep the given
temperature; the gas between them cools as it speeds up and is heated by friction and by
the walls. The thin-gap mass, momentum and energy equations of laminar air give the
temperature, the velocity profile and the friction as functions of the Mach number. For
slow gas this is the exact laminar friction.

Taken from published correlations: wall friction in transition and turbulence
(Churchill 1977, with the plate correction of Jones 1976), the matching velocity
profile and the wall heat transfer in turbulence.

**Folds, in both solvers.** Where two faces meet at an angle the pressure falls by
`K rho V^2 / 2`, with `V` the velocity across the fold. `K` was computed beforehand from 2D
laminar Navier-Stokes solutions of a single bend with the same gap on both sides, for turns
of 10 to 130 degrees and `m' / mu` (half the Reynolds number above) from 10 to 500. Outside
this range the last value is used, with a warning. The losses of all folds are added up.
`--no-bend-losses` leaves them out.

## Limits

- **Checked against 3D flow runs on one real crack only**: the fitted
  `examples/deap/4_brazilian`, `--inlet reservoir`, against fine 3D OpenFOAM results that
  are good to about 0.5 % at 0.1 bar over and 0.8 % at 1 and 4 bar over. The goal was 2 %.

  | Over (bar) | `3d` | `network` |
  |---|---|---|
  | 0.1 | within 0.3 % | 0.6 % off |
  | 1 | within 0.3 % | 1.0 % off |
  | 4 | within 0.8 % | 2.4 % off, goal missed |

  The `network` column is not a blind test: the loss at folds was added after a first
  comparison with the same results (3.1 % off at 4 bar).

- **Branched raw cracks at 4 bar are not confirmed.** Only the network solver takes them. On
  one hidden made-up Y with smooth, straight branches (24 to 45 um) at 4 bar over, scored
  once, it is 1.2 % off a fine 2D OpenFOAM result that is good to about 1 %; the shares of
  the branches differ by 0.4 points. That tests the junction, not the many folds of raw cracks.
- Turbulent flow in either solver (Reynolds number above 2300) is not confirmed on a real
  crack either: the two differ by 9.1 % on
  `examples/deap/2_large` at 4 bar over.
- The tests compare with closed-form solutions and one-dimensional integrations of the
  same equations, and at low pressure with the LCL solver (within 1 % on `examples/input`
  and `examples/deap/4_brazilian`, network solver).
- Network solver: with one gap per face, as in raw DEAP faces, and a high Reynolds number,
  there may be no steady solution with the whole turning term. The result is then `incomplete`; the
  missing part lowers the flow.
- Raw faces are coarse where the gap changes quickly. Check with `--refinement 2`: on the
  raw faces of `4_brazilian` at 0.1 bar the leak falls from 4.66e-6 to 4.31e-6 kg/s; a mesh
  refined much further gives 4.18e-6 (without the loss at folds). That
  takes longer: up to 5 minutes per pressure on one core, against less than 1 minute without it.
- The laminar table of the network solver was tested to 0.5 % on tapered gaps. Very short
  throats and sudden steps are outside it. It is computed for air (heat capacity ratio 1.4).
- The loss at folds holds for laminar gas and equal gaps. There is none where three or more
  faces meet and none at a sudden change of the gap. Folds closer than about 6 gaps, and
  turbulent or fast gas in a fold, were not tested.
- The 3D solver may not converge on very rough sheets at a high Reynolds number. A narrow
  section inside the crack that is shallow and lies steeply oblique to the flow is reported
  as choked too rarely (`choked_share` too low); the leak is limited correctly there only if
  the solver converges. Any narrow section needs several cells over its length: a choked
  leak is slightly too high on coarse grids; check with `--refinement 2`.
- Not modelled: roughness finer than the faces, heating of the walls, steam and
  condensation, rarefied gas in gaps near 0.1 um. The network solver also leaves out
  developing profiles at the inlet.
- Faces narrower than their gap are counted in a warning: averaging across the gap does
  not hold there.
- The crack does not move under the gas pressure.
- Holes are round and go straight through along z (after `--orientation`).
