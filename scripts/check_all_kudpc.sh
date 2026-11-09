#!/usr/bin/env bash
# Login-side scheduler/CTest controller. Every build and test payload uses sbatch+srun.
set -euo pipefail
repo=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
build=${1:?Usage: bash scripts/check_all_kudpc.sh SHARED_BUILD_DIR [fast|slow|all]}
suite=${2:-all}
case "$suite" in fast|slow|all) ;; *) echo "Expected fast, slow or all" >&2; exit 2;; esac
if [[ -n ${SLURM_JOB_ID:-} ]]; then
  echo "Run this scheduler controller outside an allocation." >&2
  exit 2
fi
hostname
if ! type module >/dev/null 2>&1; then source /usr/share/Modules/init/bash; fi
current=$(module -t list 2>&1 | awk '/^Sys[A-Z]/{print;exit}')
if [[ -n $current ]]; then module switch "$current" SysB; else module load SysB; fi
module list
spartition
qgroup || true
export SLURM_CONF=/etc/slurm/sysB/slurm.conf
export PLASMASIM_CHECK_SCHEDULER=kudpc
export PYTHONDONTWRITEBYTECODE=1
python=${PLASMASIM_PYTHON:-python3}
mkdir -p "$build"
build=$(cd "$build" && pwd)
# Compile on eight physical cores. CTest is a serial scheduler controller below,
# so only one child job is pending/running at a time (maximum eight cores).
"$python" "$repo/scripts/kudpc_check_job.py" --threads 8 --workdir "$build/build-check" -- \
  bash -c 'cmake -S "$1" -B "$2" -DCMAKE_CXX_COMPILER=mpiicpx -DCMAKE_BUILD_TYPE=Release -DPython3_EXECUTABLE="$3" -DPLASMASIM_PYTHON_FIXTURES="${PLASMASIM_FIXTURES:-}" && cmake --build "$2" -j8' \
  bash "$repo" "$build" "$python"
label='fast|slow'
if [[ $suite != all ]]; then label=$suite; fi
ctest --test-dir "$build" -j1 -L "$label" --output-on-failure --no-tests=error
