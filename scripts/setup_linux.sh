#!/usr/bin/env bash
set -euo pipefail

project_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
venv_dir="${project_dir}/.venv"
venv_python="${venv_dir}/bin/python"
ready_marker="${venv_dir}/.dem-crack-mesher-ready"
requirements_path="${project_dir}/requirements.txt"
constraints_path="${project_dir}/constraints-baseline.txt"
export PYTHONNOUSERSITE=1

# The pinned packages (constraints-baseline.txt) have ready-made builds for
# these Python versions, which CI tests; newer ones would compile SciPy and
# NumPy from source, which needs compilers and OpenBLAS and usually fails.
minimum_minor=10
maximum_minor=13
supported="3.${minimum_minor} to 3.${maximum_minor}"
version_check="import sys; v = sys.version_info; print('.'.join(map(str, v[:3]))); \
raise SystemExit(0 if v.major == 3 and ${minimum_minor} <= v.minor <= ${maximum_minor} else 3)"

check_only=0
if [[ $# -gt 1 ]]; then
  echo "Usage: $0 [--check-only]" >&2
  exit 2
fi
if [[ $# -eq 1 ]]; then
  if [[ "$1" != "--check-only" ]]; then
    echo "Unknown option: $1" >&2
    echo "Usage: $0 [--check-only]" >&2
    exit 2
  fi
  check_only=1
fi

for required_path in "${requirements_path}" "${constraints_path}"; do
  if [[ ! -f "${required_path}" ]]; then
    echo "Required setup file is missing: ${required_path}" >&2
    exit 1
  fi
done

if [[ -n "${PYTHON_BIN:-}" ]]; then
  candidate_names=("${PYTHON_BIN}")
else
  candidate_names=("python3.13" "python3.12" "python3.11" "python3.10" "python3" "python")
  # A Python installed with uv (for example: uv python install 3.13).
  if command -v uv >/dev/null 2>&1; then
    if uv_python="$(uv python find ">=3.${minimum_minor},<3.$((maximum_minor + 1))" 2>/dev/null)"; then
      candidate_names+=("${uv_python}")
    fi
  fi
fi

python_bin=""
python_version=""
rejections=()
for candidate_name in "${candidate_names[@]}"; do
  if ! command -v "${candidate_name}" >/dev/null 2>&1; then
    continue
  fi
  candidate_path="$(command -v "${candidate_name}")"
  status=0
  candidate_version="$("${candidate_path}" -c "${version_check}" 2>/dev/null)" || status=$?
  if [[ "${status}" -eq 3 ]]; then
    rejections+=("${candidate_name}: Python ${candidate_version} is not ${supported}")
    continue
  elif [[ "${status}" -ne 0 ]]; then
    rejections+=("${candidate_name}: could not run Python")
    continue
  fi
  python_bin="${candidate_path}"
  python_version="${candidate_version}"
  break
done

if [[ -z "${python_bin}" ]]; then
  echo "Python ${supported} was not found." >&2
  for rejection in "${rejections[@]}"; do
    echo "  ${rejection}" >&2
  done
  echo "The pinned packages have ready-made builds for Python ${supported} only." >&2
  echo "Install one and run this script again, for example with uv:" >&2
  echo "  uv python install 3.13" >&2
  echo "or with Conda:" >&2
  echo "  conda create -n dem-crack-mesher python=3.13" >&2
  echo "  conda activate dem-crack-mesher" >&2
  echo "  PYTHON_BIN=python ./scripts/setup_linux.sh" >&2
  exit 1
fi

echo "Project root: ${project_dir}"
echo "Selected Python: ${python_bin} (${python_version})"

if [[ "${check_only}" -eq 1 ]]; then
  echo "Setup check passed. No environment was created."
  exit 0
fi

if [[ ! -x "${venv_python}" ]]; then
  echo "Creating virtual environment: ${venv_dir}"
  "${python_bin}" -m venv "${venv_dir}"
elif ! venv_version="$("${venv_python}" -c "${version_check}" 2>/dev/null)"; then
  # Typically left by an earlier attempt with an unsupported Python.
  echo "The existing .venv (Python ${venv_version:-that does not run}) is not usable; recreating it with Python ${python_version}."
  "${python_bin}" -m venv --clear "${venv_dir}"
else
  echo "Reusing virtual environment: ${venv_dir} (Python ${venv_version})"
fi

rm -f "${ready_marker}"
"${venv_python}" -m pip install --no-user --upgrade pip
"${venv_python}" -m pip install --no-user \
  -r "${requirements_path}" \
  -c "${constraints_path}"
"${venv_python}" -c "import h5py, matplotlib, meshio, numpy, pywt, scipy; print('Import check passed.')"
"${venv_python}" -c "import sys; print('.'.join(map(str, sys.version_info[:3])))" > "${ready_marker}"

echo "Linux environment is ready."
echo "Launch the GUI with: ${project_dir}/scripts/run_linux.sh"
echo "Run an INI file with: ${project_dir}/scripts/run_linux.sh --headless CONFIG"
echo "List every command with: ${project_dir}/scripts/run_linux.sh --help"
