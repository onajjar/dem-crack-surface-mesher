"""DEM Crack Surface Mesher: crack surfaces, volume meshes and flow through them.

Start the tool with ``python dem_crack_mesher.py`` in the repository folder
(``--help`` lists every command). The code is grouped by topic:

app/            the windows and the headless runner (start here when reading)
surface/        crack surfaces: DEAP fitting, MATLAB-compatible arithmetic, sources
mesh/           volume meshes: Python HEXA8 mesher, hole fills, chambers, STL, BDF
flow/           flow through the crack: LCL solver, its Cast3M backend, OpenFOAM
characterization/ roughness, aperture and flow statistics of a crack surface
runtime/        finding Cast3M and OpenFOAM on Windows, Linux and WSL
castem/         the original Cast3M workflow (formerly T13), kept byte-for-byte unchanged
"""
