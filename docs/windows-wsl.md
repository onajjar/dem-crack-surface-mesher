# Running OpenFOAM and Linux Cast3M through WSL on Windows

OpenFOAM has no native Windows build, and the Windows Cast3M executable can be
blocked by Smart App Control (see the README troubleshooting entry). On the
`windows` branch the tool can hand both to a Linux distribution under WSL 2
while the case and run folders stay in their Windows locations: WSL sees
`C:\...` as `/mnt/c/...`, so results appear next to the files the tool wrote.

Everything else (Python-only meshing, DEAP fitting, LCL flow and all
post-processing) runs natively on Windows and does not need WSL.

## 1. Install a distribution

WSL itself is not enough; a Linux distribution must be installed:

```powershell
wsl --install -d Ubuntu
wsl -l -v
```

Run the install in a terminal you can type into: on first start the
distribution asks for a new Linux user name and password, and until that is
answered every other `wsl -d Ubuntu` call waits (the tool reports "did not
answer within 60 s"). If the setup was started somewhere you cannot see, stop
it and start it again in your terminal:

```powershell
wsl --terminate Ubuntu
wsl -d Ubuntu
```

`(Get-ItemProperty HKCU:\Software\Microsoft\Windows\CurrentVersion\Lxss\*).RunOOBE`
shows `1` while the first-run setup is still pending.

Then install the basic tools inside it (this asks for the Linux password):

```bash
sudo apt update && sudo apt install -y build-essential curl wget ca-certificates
```

The tool uses the default distribution. Set `DEM_WSL_DISTRO` to choose another
one, for example `$env:DEM_WSL_DISTRO = 'Ubuntu-24.04'`. Docker Desktop's
internal distributions are ignored.

## 2. OpenFOAM

Install one OpenFOAM flavour inside the distribution, following the official
instructions for its current version:

- OpenFOAM.org (`openfoam_version = org`, `foamRun` cases):
  <https://openfoam.org/download/> (Ubuntu packages, installed under
  `/opt/openfoamNN`).
- OpenFOAM.com (`openfoam_version = com`, the exporter default,
  `simpleFoam`/`rhoSimpleFoam` cases): <https://develop.openfoam.com/Development/openfoam/-/wikis/precompiled/debian>
  (installed under `/usr/lib/openfoam/openfoamYYMM`).

Tested with Ubuntu 26.04.1 LTS and OpenFOAM.com v2412
(`curl -s https://dl.openfoam.com/add-debian-repo.sh | sudo bash`, then
`sudo apt install openfoam2412-default`).

Check what the tool finds:

```powershell
python dem_crack_mesher.py openfoam-run --check
```

It searches `/opt/openfoam*`, `/usr/lib/openfoam/openfoam*`,
`/opt/OpenFOAM/OpenFOAM-*` and `~/OpenFOAM/OpenFOAM-*`, prefers the flavour the
case was exported for and then the newest version. For an installation
elsewhere, set `OPENFOAM_BASHRC` to the Linux path of its `etc/bashrc`. A case
exported for one flavour is not run with the other: export it again with the
matching `openfoam_version`.

### Running a case

- **Scientific Workbench:** after a mesh run with **Export an OpenFOAM case**,
  press **Run case in OpenFOAM** on the Mesh tab.
- **Headless:** set `run_openfoam = true` next to `export_openfoam = true` in
  `[mesh]`. The report stores the run under `mesh.openfoam.run`, and the run
  counts as failed when OpenFOAM does not finish.
- **Command line:** `python dem_crack_mesher.py openfoam-run path\to\openfoam_case --report run.json`.

The runner sources OpenFOAM's `bashrc`, runs the case's `Allrun`, writes the
whole output to `log.Allrun`, and counts the run as completed when the solver
log ends with `End`. It reports the final time and the last value of each
`flowRate_<patch>` function object (`postProcessing/flowRate_*`). Open
`<case>.foam` in ParaView for the fields.

Cases on a Windows drive run slower than inside the Linux file system. For
large cases, copy the case into the distribution (`~/cases/...`), run it there
with `./Allrun`, and copy the results back.

## 3. Cast3M under WSL

A Linux Cast3M build (from the Cast3M site, <https://www-cast3m.cea.fr/>) can
replace the Windows launcher for meshing (`python`/`reference` modes), FISS
and `backend = castem` in LCL. Install it inside the distribution, then either
let the tool find it or name it.

The tool looks for `castemNN` on the login `PATH`, then in
`~/CASTEM20NN/bin`, `/u/logiciels/CASTEM`, `/opt/cast3m`, `/opt/CASTEM` and
`/usr/local/cast3m`. To name it explicitly:

```powershell
$env:CASTEM_PATH = 'wsl:/home/me/CASTEM2025/bin/castem25'
$env:CASTEM_PATH = 'wsl:Ubuntu:/home/me/CASTEM2025/bin/castem25'   # with a distribution
```

`CASTEM_BACKEND` chooses between the two:

| Value | Behaviour |
|---|---|
| `auto` (default) | Use the Windows launcher when it runs. When a WSL Cast3M exists and the Windows launcher has not been checked, the tool runs a one-line probe deck with it once; a blocked launcher makes it use WSL. |
| `native` | Always the Windows launcher (the previous behaviour). |
| `wsl` | Always the WSL Cast3M; an error when none is found. |

The WSL launcher is reached through a small generated wrapper,
`%LOCALAPPDATA%\dem-crack-surface-mesher\castemNN-wsl.cmd`, that starts the
Linux launcher in the run folder, so the rest of the tool calls it like the
Windows `.bat`. The probe results are kept in `castem-probe.json` in the same
folder (a working launcher for 30 days, a blocked one for a day, and again
after the launcher changes); delete the file to probe again. The headless
report records the backend under `castem`, and the LCL tab shows "Found in
WSL (distribution)".

## Without WSL

When no distribution is installed, the tool behaves as before: the Windows
Cast3M launcher is used, and **Run case in OpenFOAM** reports that OpenFOAM was
not found. The exported case can still be run in Docker or on a Linux machine
(`./Allrun` in the case folder).
