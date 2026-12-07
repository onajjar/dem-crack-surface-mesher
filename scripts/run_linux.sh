#!/usr/bin/env bash
# Start DEM Crack Surface Mesher with the .venv made by scripts/setup_linux.sh.
# Same arguments as dem_crack_mesher.py: no argument opens the Workbench,
# --headless CONFIG runs an INI file, --help lists the other commands.
set -euo pipefail

project_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
python_bin="${project_dir}/.venv/bin/python"

if [[ ! -x "${python_bin}" || ! -f "${project_dir}/.venv/.dem-crack-mesher-ready" ]]; then
  echo "The local Python environment is missing or its setup did not finish." >&2
  echo "Run scripts/setup_linux.sh first (again after a failed attempt)." >&2
  exit 2
fi

runtime_cache="${TMPDIR:-/tmp}/dem-cfd-crack-matplotlib"
mkdir -p "${runtime_cache}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-${runtime_cache}}"
export PYTHONNOUSERSITE=1

exec "${python_bin}" "${project_dir}/dem_crack_mesher.py" "$@"
