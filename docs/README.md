# Documentation

Start with the [README](../README.md): what the tool does, where things are,
installation and a quick start. The guides below go deeper, one topic each.

## Install and run

| Guide | Contents |
|---|---|
| [linux.md](linux.md) | Linux installation, commands and diagnostics |
| [windows-wsl.md](windows-wsl.md) | OpenFOAM and a Linux Cast3M through WSL 2 on Windows |
| [docker.md](docker.md) | The container image, from first steps to custom cases |
| [scientific-workbench.md](scientific-workbench.md) | The Workbench window, tab by tab |
| [headless-runner.md](headless-runner.md) | Running an INI file without a window; every INI key |

## Surfaces

| Guide | Contents |
|---|---|
| [surface-generation.md](surface-generation.md) | CSV, synthetic fractal and constant-plane surface sources |
| [deap-surface-fitting.md](deap-surface-fitting.md) | Fitting raw DEAP results in Python, MATLAB-compatible |
| [synthetic-crack-generation.md](synthetic-crack-generation.md) | Synthetic cracks that match a measured one |

## Meshes

| Guide | Contents |
|---|---|
| [python-only-meshing.md](python-only-meshing.md) | Source-free Python HEXA8 meshing |
| [python-hole-interpolation.md](python-hole-interpolation.md) | Bulk inflated hole fills for the Cast3M path |
| [single-mesh-source.md](single-mesh-source.md) | The single Cast3M mesh source and inlet/outlet chambers |
| [mesh-coordinate-frame.md](mesh-coordinate-frame.md) | Coordinate frame of the mesh outputs |

## Flow

| Guide | Contents |
|---|---|
| [lcl-flow.md](lcl-flow.md) | Local cubic law flow solver and post-processing |
| [openfoam-export.md](openfoam-export.md) | OpenFOAM case export and runs |

## Characterization

| Guide | Contents |
|---|---|
| [characterization.md](characterization.md) | Aperture, roughness, wavelet and flow statistics |
| [characterization-equations.md](characterization-equations.md) | The physical equations and estimators (copied into every export) |
| [characterization-implementation-report.md](characterization-implementation-report.md) | How the characterization was implemented and checked |

## Verification and provenance

| Item | Contents |
|---|---|
| [provisional-verification.md](provisional-verification.md) | Verification of the scientific bulk-hole path |
| [source-audit.md](source-audit.md) | Audit of the immutable baseline sources (dated record) |
| [validation/](validation/) | Frozen evidence: MATLAB parity, DEAP reports (not edited) |
| [workflow.puml](workflow.puml), [assets/](assets/) | Source of the workflow figure; images used by the docs |
