# DEM Crack Surface Mesher

Research software for reconstructing and characterizing three-dimensional
crack surfaces from discrete-element (DEM) data, generating CFD-ready meshes
as NASTRAN BDF models or OpenFOAM cases, and computing crack flow with the
local cubic law for leakage studies.

[![Windows branch](https://img.shields.io/badge/Windows-current%20version-0078D4?logo=windows)](https://github.com/onajjar/dem-crack-surface-mesher/tree/windows)
[![Linux branch](https://img.shields.io/badge/Linux-native%20port-FCC624?logo=linux&logoColor=black)](https://github.com/onajjar/dem-crack-surface-mesher/tree/linux)
[![Docker](https://img.shields.io/badge/Docker-headless%20workflow-2496ED?logo=docker&logoColor=white)](https://github.com/onajjar/dem-crack-surface-mesher/blob/linux/docs/docker.md)
[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![DOI](https://img.shields.io/badge/DOI-10.1016%2Fj.nucengdes.2025.114718-2F6F9F)](https://doi.org/10.1016/j.nucengdes.2025.114718)

> **Choose a platform branch before cloning.** The default `main` branch is
> the project landing page; the complete applications, examples, tests, and
> technical documentation are maintained in the platform branches below.

## Choose your platform

| Distribution | Branch | Intended use | Documentation |
|---|---|---|---|
| **Windows** | [`windows`](https://github.com/onajjar/dem-crack-surface-mesher/tree/windows) | Windows desktop/headless workflows and Docker Desktop with Linux containers | [Windows README](https://github.com/onajjar/dem-crack-surface-mesher/blob/windows/README.md) · [Docker guide](https://github.com/onajjar/dem-crack-surface-mesher/blob/windows/docs/docker.md) |
| **Linux** | [`linux`](https://github.com/onajjar/dem-crack-surface-mesher/tree/linux) | Native desktop/headless workflows and Docker Engine | [Linux README](https://github.com/onajjar/dem-crack-surface-mesher/blob/linux/README.md) · [Linux guide](https://github.com/onajjar/dem-crack-surface-mesher/blob/linux/docs/linux.md) · [Docker guide](https://github.com/onajjar/dem-crack-surface-mesher/blob/linux/docs/docker.md) |

Both distributions preserve the immutable historical T13 runtime files. The
Linux port adds native process and executable discovery without rewriting that
scientific baseline.

[![Scientific Workbench showing the mesh and hole controls](docs/assets/scientific-workbench.png)](docs/assets/scientific-workbench.png)

## MATLAB fitting and contact verification

The updated Python reconstruction is checked against 216 frozen MATLAB R2025b
reference cases: 32 real DEAP scenarios, 160 arbitrary-point fits and 24 paired
surface/contact cases. Native Windows and Linux checks cover Python 3.10 and
3.13, with exact agreement of the tested contact decisions.

Read the [comparison report, figures and reproducible evidence](https://github.com/onajjar/dem-crack-surface-mesher/tree/linux/docs/validation/matlab-parity-2026-09-06)
for numerical tolerances, input coverage and physical limitations. Both platform
branches contain the same verified fitting core and the reference tests.

Touching walls remain closed in the reconstructed surfaces. The current
Python-only HEXA8 volume mesher requires positive aperture and reports contact
patches during preflight; see the report before choosing a meshing workflow.

## Docker quick start (no host Python)

Docker builds one reusable Linux image containing Python and the recorded
dependencies. Each command then starts a disposable container, while generated
files remain on the host in `container-output`:

```text
project + Dockerfile -> image -> temporary container -> container-output
```

On Windows, install Docker Desktop and select Linux-container mode. On Linux,
install Docker Engine with the Compose plugin. Then run:

```console
git clone --branch linux --single-branch https://github.com/onajjar/dem-crack-surface-mesher.git converter-docker
cd converter-docker
docker compose build
docker compose run --rm mesher
docker compose run --rm mesher --headless examples/docker/constant-planes.ini --validate-only
docker compose run --rm mesher --headless examples/docker/constant-planes.ini
```

The included constant-plane example requires no host Python, Conda, Cast3M, or
Gmsh. The image is intentionally headless; use a native platform setup for the
Tk desktop workbench. See the illustrated [Docker and containers guide](https://github.com/onajjar/dem-crack-surface-mesher/blob/linux/docs/docker.md)
for concepts, installation links, mount examples, commands, and troubleshooting.

## Native quick start

### Windows

```powershell
git clone --branch windows --single-branch https://github.com/onajjar/dem-crack-surface-mesher.git converter-windows
cd converter-windows
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\scripts\setup_windows.ps1
.\.venv\Scripts\Activate.ps1
python castem_pipeline_gui_scientific.py
```

Run these commands from the cloned project folder, not from
`C:\Windows\System32`. The setup script accepts Python 3.10 or newer from an
active Conda environment or the `python`, optional `py -3`, or `python3`
commands; the `py` launcher is not required. Its execution-policy override is
limited to the setup process.

### Linux

```bash
git clone --branch linux --single-branch https://github.com/onajjar/dem-crack-surface-mesher.git converter-linux
cd converter-linux
./scripts/setup_linux.sh
./run_linux.sh
```

The Linux setup script requires Python 3.10 or newer. It uses `PYTHON_BIN`
when provided, otherwise tries `python3` and then `python`, including the
`python` command supplied by an active Conda environment.

Cast3M and Gmsh are external applications and are not installed by the Python
requirements. The source-free Python meshing backend remains available when
Cast3M is not installed. Git LFS is required to download the larger bundled
DEAP example datasets.

## Main capabilities

- Load existing crack-surface CSV matrices or fit raw DEAP HDF5 results with a
  MATLAB-compatible Python quadratic LOESS reconstruction.
- Generate reproducible constant or directional fractal crack surfaces.
- Characterize aperture, tortuosity, roughness, Hurst scaling, orientation,
  connectivity, and hydraulic proxies.
- Generate structured HEXA8 crack meshes with Cast3M or the source-free Python
  backend.
- Model circular and shaped through-holes, inlet/outlet chambers, and graded
  mesh regions.
- Export NASTRAN BDF, MED, and STL data for downstream CFD workflows. Meshes
  of fitted DEAP surfaces are written in the
  [original DEAP axes](https://github.com/onajjar/dem-crack-surface-mesher/blob/linux/docs/mesh-coordinate-frame.md)
  by default.
- Export any mesh as a ready-to-run
  [OpenFOAM case](https://github.com/onajjar/dem-crack-surface-mesher/blob/linux/docs/openfoam-export.md)
  (OpenFOAM.com or OpenFOAM.org) with named patches, cell zones, and flow-rate
  monitors.
- Solve the
  [local cubic law (LCL)](https://github.com/onajjar/dem-crack-surface-mesher/blob/linux/docs/lcl-flow.md)
  on the crack surface inside the tool: mass flow, hydraulic opening, and
  pressure, temperature, and velocity fields, on the projected or the inclined
  plane, with a modification factor `eta` that can depend on the opening. The
  built-in solver needs no external program; Cast3M can solve the same problem
  when it is installed.
- Optionally evaluate crack flow with Cast3M's `FISS` operator.

## Scientific workflow

[![Scientific workflow: surface sources, canonical surface and Workbench, then characterization, mesh, LCL flow and FISS flow](docs/assets/workflow.png)](docs/assets/workflow.png)

Every surface source gives the same canonical surface. From the Scientific
Workbench or the headless runner, each branch is optional: characterization,
meshing with the Python-only default or Cast3M, the LCL flow calculation, and
the FISS flow calculation. The figure is drawn with PlantUML from
[`docs/workflow.puml`](https://github.com/onajjar/dem-crack-surface-mesher/blob/linux/docs/workflow.puml).

## Citation

If this software or its reconstruction workflow contributes to research or a
publication, please cite:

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

Each platform branch contains `CITATION.cff` and `CITATION.bib` metadata for
reference managers and automated citation tools.

## Repository policy

- `main` is the public project landing page and platform selector.
- `windows` contains the maintained Windows distribution.
- `linux` contains the native Linux distribution.
- Generated solver, mesh, and characterization outputs stay outside Git unless
  they are deliberately reviewed examples.
- The files listed in `BASELINE_SHA256SUMS` remain byte-for-byte protected in
  the implementation branches.

Contribution and security guidance are available in the maintained source
branches: [Contributing](https://github.com/onajjar/dem-crack-surface-mesher/blob/linux/CONTRIBUTING.md),
[Code of Conduct](https://github.com/onajjar/dem-crack-surface-mesher/blob/linux/CODE_OF_CONDUCT.md),
and [Security](https://github.com/onajjar/dem-crack-surface-mesher/blob/linux/SECURITY.md).

## License

Released under the [MIT License](LICENSE). `source_codes/fiss.eso` in the
implementation branches is Cast3M operator source and keeps its original terms.
