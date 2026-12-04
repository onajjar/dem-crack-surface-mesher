# Local cubic law (LCL) flow

## Purpose

The LCL stage computes the flow through the crack directly on the structured
surface grid (`x`, `y`, `zmin`, `zmax`), without a 3D mesh and without an
external solver. It gives the mass flow, the hydraulic opening and the
pressure, temperature and velocity fields, and draws them in the tool.

It runs from the **LCL flow** tab of the Scientific Workbench, from the headless
runner (`operation = lcl` or `[lcl] enabled = true`) and from the command line
(`dem_crack_mesher/flow/lcl_flow.py`). The built-in solver needs only NumPy, SciPy, h5py and
Matplotlib, which the tool already requires. When Cast3M is installed, the same
finite-element problem can be solved by Cast3M instead.

| File | Role |
|---|---|
| `dem_crack_mesher/flow/lcl_flow.py` | settings, geometry, permeability tensor, solver, result files, command line |
| `dem_crack_mesher/flow/lcl_postprocess.py` | field maps, 3D view, profiles, flow curve, text digest |
| `dem_crack_mesher/app/lcl_gui.py` | the **LCL flow** tab and the post-processing window |
| `dem_crack_mesher/flow/lcl_castem.py` | optional Cast3M backend (GIBIANE deck, launch, result parsing) |

## Model

The crack is a thin gap between two walls `zmin(x, y)` and `zmax(x, y)` given in
the fitted frame (crack plane `x-y`, opening along `z`). The depth-averaged
creeping flow obeys

```text
ideal gas (isothermal):   div( K grad P^2 ) = 0
incompressible fluid:     div( K grad P   ) = 0
```

with the pressure imposed on the inlet and outlet edges and no flux through the
two side edges. `K` is the transmissivity tensor per cell:

| `plane` | Tensor | Meaning |
|---|---|---|
| `inclined` (default) | `K = eta (e^3/12) sqrt(det G) G^-1`, `G = I + grad z_m grad z_m^T` | the law is written on the local mid-surface `z_m = (zmin + zmax)/2`; `K` is anisotropic where the crack is inclined |
| `projected` | `K = eta (e^3/12) I` | the law is written on the horizontal projected plane |

| `aperture` | Opening `e` used by the law |
|---|---|
| `normal` (default) | wall-normal gap `e_n = e_z / sqrt(1 + |grad z_m|^2)` |
| `vertical` | `e_z = zmax - zmin`, measured along the opening axis |

`plane = inclined` with `aperture = normal` is the complete form. `projected`
with `normal` drops the longer path and the tensor rotation; `projected` with
`vertical` is the classical cubic law on the projected plane. On a rough crack
each simplification raises the computed flow.

The mass flow follows from the conductance `G` of the unit problem
(`K = e^3/12`, potential 1 on the inlet and 0 on the outlet):

```text
ideal gas:        m = G (P_in^2 - P_out^2) / (2 mu R_s T)
incompressible:   m = rho G (P_in - P_out) / mu
hydraulic opening e_h = (12 G L / b)^(1/3)         L: length along the flow, b: width
bulk Reynolds     Re = 2 m / (mu b)
```

Velocities are the mass flux divided by the density and by the opening used by
the law; on the inclined plane the velocity is tangent to the mid-surface, so
it has a `z` component.

### Discretisation

Bilinear four-node finite elements on the rectilinear surface grid, one element
per grid cell, with the element matrices integrated exactly. Per cell, the
slope is the mean of the two opposite edge differences of the mid-surface and
the opening the mean of the four corner gaps. `refinement = n` splits every
surface cell into `n x n` cells with bilinearly interpolated walls. Non-uniform
grids are supported.

**Contact.** A cell is closed when one of its corners has a gap below
`contact_threshold` (default 1 um). Open cells that reach neither the inlet nor
the outlet are left out and reported. If no open path joins the inlet to the
outlet, the flow is zero and the summary says so.

**Grid convergence.** `Grid convergence` in the tab (or `--convergence 1,2,4`)
solves three refinement levels and reports the change of the conductance, the
apparent order and a Richardson estimate. The method is second order on smooth
cracks.

## Modification factor eta

`eta` multiplies the tensor. It is a number or an expression evaluated in every
cell, so it can depend on the local opening:

```ini
eta = 0.5
eta = min(1, (e_um/100)**1.2)
eta = where(e < 5e-5, 0.3, 1)
eta = 0.2 + 0.8*tanh(e/e_mean)
eta = table(e)
eta_table = eta_table.csv
```

| Name | Value |
|---|---|
| `e` | opening used by the law (m): `e_n` or `e_z` according to `aperture` |
| `e_n`, `e_z` | wall-normal gap and vertical opening (m) |
| `e_um`, `e_mm` | `e` in micrometres and millimetres |
| `e_mean` | area mean of `e` over the open cells (m) |
| `slope` | norm of the mid-surface slope |
| `x`, `y` | cell-centre coordinates (m) |

Operators `+ - * / ** %`, comparisons, `a if cond else b`, and the functions
`min`, `max`, `clip`, `where`, `abs`, `sqrt`, `exp`, `log`, `log10`, `tanh`,
`sin`, `cos`, `power` and `table` are accepted. Powers are written `**`. The
expression is parsed as arithmetic only; it is never executed as Python code.

`table(e)` interpolates linearly in a two-column text file (opening in metres,
`eta`); the end values are held outside the table. A relative `eta_table` path
is resolved against the INI file (headless) or the working directory (tab).

`eta_x` and `eta_y` give different factors along `x` and `y`. The tensor is
scaled as `K11 eta_x`, `K22 eta_y`, `K12 sqrt(eta_x eta_y)`, which keeps it
symmetric positive definite. An empty field takes the value of `eta`.

`eta` must be finite and not negative. Cells where it is zero are treated as
closed. Values above 1 are accepted and reported.

In the tab, the factor is entered as a constant, a power law
`min(1, (e/e0)^n)`, a free expression or a table, and the curve `eta(e)` is
drawn above the histogram of the cell openings as it is typed.

## Temperature

By default the law is isothermal: the gas is at the wall temperature
`temperature` everywhere and the temperature field is uniform.

Setting `inlet_temperature` to another value adds a thermal entry model for an
ideal gas. The gas enters at `inlet_temperature`, exchanges heat with both
walls with the Nusselt number of laminar flow between isothermal plates
(`nusselt_number`, default 7.5407 on the hydraulic diameter `2e`), and its
density and viscosity follow the local temperature (`viscosity_model =
constant` or `sutherland`). The enthalpy balance is conservative and first
order (upwind) and is iterated with the flow until both converge. The summary
gives the outlet mixing temperature, the wall heat rate, the energy balance
and the thermal entry length.

In a thin crack the entry length is usually far shorter than a grid cell: the
gas then reaches the wall temperature inside the first row of cells, and the
tool reports it. This model is an extension of the isothermal law, with the
usual assumptions of a depth-averaged description (fully developed transverse
profile, no axial conduction, isothermal walls).

## Cast3M backend

`backend = castem` solves the same problem with Cast3M (`MODE ... 'THERMIQUE'
'ANISOTROPE'`, `COND`, `BLOQ`/`DEPI`, `RESO`, `REAC` on `QUA4` elements). The
tool writes the cell tensors, renders the deck `lcl_darcy.dgibi`, runs Cast3M
and reads the nodal potential back. Fluxes, velocities, temperature and
figures are then computed as for the built-in solver.

Every Cast3M solution is checked against the equations assembled by the tool,
and the first one is compared with the built-in solver; the differences are
stored in `summary["backend"]`. The decks, inputs and logs are kept in
`<output_directory>/castem/solve_0001/` (one folder per solve; the thermal
coupling needs several).

The option is offered when the launcher of `castem_version` is found
(`castemNN` on `PATH` on Linux, `castemNN.bat` on Windows; `CASTEM_PATH`
overrides the search). Without Cast3M the built-in solver is used and nothing
else changes. `castem_template` replaces the deck by a GIBIANE file holding the
`@@NXC@@`, `@@NYC@@`, `@@FDIR@@`, `@@FSGN@@` and `@@FIELD@@` placeholders
(`python3 dem_crack_mesher.py lcl-castem-deck my_deck.dgibi` writes the built-in deck as a starting
point). A custom deck must solve the same problem, with potential 1 on the
inlet and 0 on the outlet; the tool stops if its solution does not satisfy the
assembled equations.

## Use

### Scientific Workbench

1. Select the crack surface in tab 1 (CSV files, DEAP fit, fractal or constant
   surface) and a working directory.
2. Open **LCL flow**. Choose the plane and the opening, enter `eta`, the fluid,
   the pressures (one value, a list `a, b, c` or a range `start:stop:step`), the
   temperatures, the flow direction and the refinement. Choose the solver.
3. **Run LCL simulation**. The log shows the mass flow of every load and the
   Results box the digest.
4. **Post-process results** opens the fields: pressure, temperature, velocity
   magnitude and components, mass flux, density, Reynolds and Mach numbers,
   openings, `eta`, and the tensor components. Each can be drawn as a map (with
   streamlines) or on the 3D mid-surface. The window also gives the profiles
   along the flow, the flow curve against the inlet pressure, a four-panel
   overview and `eta(e)`. The pointer reads the value under it; the figure and
   the current field can be saved.

Closing the Workbench while an LCL calculation runs asks for confirmation: the
calculation stops with the application.

**Check surface** reads the surface and reports the grid and the contact
fraction before a run. **Save settings** and **Load settings** write and read
the `[lcl]` section of an INI file; a headless run file can be loaded directly.
`python dem_crack_mesher.py lcl-results <result folder>` opens the post-processing window alone.

### Headless INI

```ini
[run]
operation = lcl

[lcl]
enabled = true
plane = inclined
aperture = normal
eta = min(1, (e_um/100)**1.0)
inlet_pressure = 111325:201325:30000
outlet_pressure = 101325
refinement = 2
```

`operation = lcl` runs the stage alone. With any other operation, the stage
also runs when `[lcl] enabled = true`, after the mesh and FISS stages. Unknown
keys are rejected. Every option is listed with its default in
[`examples/scientific-run.ini`](../examples/scientific-run.ini), and a complete
example is [`examples/lcl/run.ini`](../examples/lcl/run.ini). The run report
(`headless-run-report.json`) stores the digest under `lcl`, and the run fails
if the stage fails.

### Command line

```bash
python3 dem_crack_mesher.py lcl-flow x.csv y.csv zmin.csv zmax.csv --workdir run \
    --set plane=projected --set "eta=min(1,(e_um/100)**1.2)" \
    --set inlet_pressure=111325:201325:30000 --convergence 1,2,4
python3 dem_crack_mesher.py lcl-flow x.csv y.csv zmin.csv zmax.csv --ini examples/lcl/run.ini
```

On Windows, call `python.exe .\dem_crack_mesher.py lcl-flow` with the same arguments.

## Options

| Key | Default | Meaning |
|---|---|---|
| `output_directory` | `lcl_results` | relative to the working directory, or absolute |
| `backend` | `python` | `python` or `castem` |
| `castem_version` | `25` | Cast3M launcher version (headless default: `[run] castem_version`) |
| `castem_template`, `castem_timeout` | empty, `3600` | custom deck, time limit of one Cast3M run (s) |
| `plane` | `inclined` | `inclined` or `projected` |
| `aperture` | `normal` | `normal` or `vertical` |
| `eta`, `eta_x`, `eta_y`, `eta_table` | `1.0`, empty | modification factor |
| `fluid` | `ideal_gas` | `ideal_gas` or `incompressible` |
| `inlet_pressure` | `111325.0` | absolute, Pa: value, list or `start:stop:step` |
| `outlet_pressure` | `101325.0` | absolute, Pa |
| `temperature` | `298.15` | wall temperature, K |
| `inlet_temperature` | `auto` | `auto` (isothermal) or the gas inlet temperature, K |
| `dynamic_viscosity` | `1.831e-5` | Pa s |
| `viscosity_model` | `constant` | `constant` or `sutherland` (`viscosity_reference_temperature`, `sutherland_constant`) |
| `gas_constant` | `287.05` | J/(kg K) |
| `heat_capacity`, `thermal_conductivity`, `nusselt_number` | `1004.4`, `0.0261`, `7.5407` | thermal entry model and Mach number |
| `density` | `auto` | incompressible fluid, kg/m3; `auto`: ideal-gas density at the mean pressure |
| `flow_direction` | `+y` | `+y`, `-y`, `+x`, `-x` |
| `refinement` | `1` | 1 to 64 |
| `contact_threshold` | `1e-6` | m |
| `thermal_tolerance`, `thermal_max_iterations` | `1e-9`, `60` | coupling loop |
| `write_csv`, `write_figures`, `figure_dpi` | `true`, `true`, `160` | exports |
| `archive_existing` | `true` | move earlier results to `_previous_lcl_runs/` |

## Outputs

All in `output_directory`:

| File | Content |
|---|---|
| `lcl_results.h5` | everything: `/geometry` (axes, walls, openings, slopes, `eta`, tensor, open-cell mask, the `eta` table when one is used), `/cases/0000...` (nodal `pressure` and `temperature`, cell velocities, mass fluxes, density, Reynolds and Mach numbers), the settings and the summary as attributes |
| `lcl_summary.json` | settings, grid and geometry statistics, conductance, hydraulic opening, one block per load, solver cross-check, warnings |
| `lcl_flow_curve.csv` | one row per inlet pressure: mass flow, hydraulic opening, Reynolds number, balance error |
| `lcl_field_*.csv` | matrices of the last load (rows `y`, columns `x`); nodal fields have one more row and column than cell fields |
| `lcl_overview.png`, `lcl_pressure.png`, `lcl_temperature.png`, `lcl_velocity.png`, `lcl_velocity_3d.png`, `lcl_opening.png`, `lcl_eta.png`, `lcl_profiles.png`, `lcl_flow_curve.png` | figures of the last load |
| `castem/` | Cast3M decks, inputs and logs (`backend = castem`) |

Closed cells hold `NaN` in the flow fields. `lcl_flow.load_results(folder)`
reads a result back as the same Python objects.

## Verification

The automated tests check the solver against closed-form solutions: parallel
plates for a gas and a liquid (flow, pressure and velocity profiles), planes
tilted along and across the flow for the three plane and opening choices,
openings in series and in parallel, `eta` as a constant, a function, a table
and an anisotropic pair, and the exponential thermal entry profile. They also
check mass conservation section by section on rough cracks with contact, the
equivalence of the four flow directions, second-order grid convergence and the
energy balance. When Cast3M is installed, its solutions are compared with the
built-in solver (agreement to solver round-off). The built-in solver was also
compared with independent Cast3M conduction models of rough cracks with
contact, synthetic surfaces and plates, with the same agreement.

## Limits

- The law neglects inertia. It overestimates the flow as the Reynolds number
  grows; a bulk Reynolds number above 300 and a Mach number above 0.3 are
  reported.
- The model is the crack surface between its inlet and outlet edges. Holes and
  chambers of the 3D mesh are not represented.
- A gap that varies quickly along the flow, or a strong roughness at the scale
  of the opening, is outside the lubrication assumption whatever the tensor.
- Open cells that touch only at a corner are joined through that point. The
  tool counts and reports them; raise the refinement to resolve such passes.
- On a strongly inclined coarse grid the discrete pressure can slightly leave
  the range of the boundary pressures; the tool reports it, and stops if `P^2`
  becomes negative near a vacuum outlet.
- The thermal entry model is for an ideal gas; the incompressible branch is
  isothermal.
