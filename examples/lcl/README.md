# Local cubic law (LCL) example

This example computes the gas flow through the bundled 50 × 50 crack with the
local cubic law and writes the pressure, temperature and velocity fields. It
needs neither Cast3M, Gmsh nor OpenFOAM.

From the repository root, on Linux:

```bash
./run_linux.sh --headless examples/lcl/run.ini --validate-only
./run_linux.sh --headless examples/lcl/run.ini
```

or on Windows:

```powershell
python.exe .\castem_pipeline_gui_scientific.py --headless .\examples\lcl\run.ini --validate-only
python.exe .\castem_pipeline_gui_scientific.py --headless .\examples\lcl\run.ini
```

The run solves four inlet pressures on the inclined mid-surface with the
wall-normal gap, a modification factor `eta = min(1, (e_um/100)**1.0)` and
each surface cell split in 2 × 2. The working directory
`_runtime/lcl-example/lcl_results/` receives:

```text
lcl_results.h5          every field of every load
lcl_summary.json        settings, conductance, hydraulic opening, one block per load
lcl_flow_curve.csv      mass flow against inlet pressure
lcl_field_*.csv         matrices of the last load
lcl_overview.png        pressure, temperature, velocity and opening maps
lcl_pressure.png  lcl_temperature.png  lcl_velocity.png  lcl_velocity_3d.png
lcl_opening.png   lcl_eta.png          lcl_profiles.png  lcl_flow_curve.png
```

Open the fields interactively with:

```bash
python3 lcl_gui.py _runtime/lcl-example/lcl_results
```

or run the same case from the **LCL flow** tab of the Scientific Workbench
(**Load settings** reads `run.ini`), then **Post-process results**.

To use a tabulated factor, set `eta = table(e)` and
`eta_table = eta_table.csv` in `[lcl]`; [`eta_table.csv`](eta_table.csv) is a
template. To solve with Cast3M, set `backend = castem` (the launcher of
`[run] castem_version` must be installed). See the
[LCL guide](../../docs/lcl-flow.md).
