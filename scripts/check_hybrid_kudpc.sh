#!/usr/bin/env bash
# Login-side controller. Every MPI executable has a fresh Slurm job step.
set -euo pipefail
if [[ $# -lt 1 || $# -gt 2 ]]; then
  echo "usage: bash scripts/check_hybrid_kudpc.sh <visible-partition> [new-output-prefix]" >&2
  exit 2
fi
export PLASMASIM_ROOT
PLASMASIM_ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
cd "$PLASMASIM_ROOT"
export PLASMASIM_EXECUTABLE=${PLASMASIM_EXECUTABLE:-./build-hybrid/plasmasim}
source scripts/kudpc_env.sh
hostname
module list
spartition
qgroup
plasmasim_prefix=${2:-runs/hybrid_verify}
mkdir -p runs/logs
for plasmasim_pair in 1:1 2:4 4:2; do
  plasmasim_ranks=${plasmasim_pair%:*}
  plasmasim_threads=${plasmasim_pair#*:}
  for plasmasim_suite in hybrid extensions baseline; do
    plasmasim_dir="${plasmasim_prefix}_${plasmasim_ranks}x${plasmasim_threads}_${plasmasim_suite}"
    plasmasim_flag=-verify_$plasmasim_suite
    [[ $plasmasim_suite != baseline ]] || plasmasim_flag=-verify
    tssrun -p "$1" -t 0:10:00 --rsc "p=$plasmasim_ranks:t=$plasmasim_threads:c=$plasmasim_threads" \
      bash -lc 'cd "$PLASMASIM_ROOT" && source scripts/kudpc_env.sh && export OMP_NUM_THREADS=$1
        if [[ $2 == -verify_hybrid ]]; then exec "$PLASMASIM_EXECUTABLE" "$2"; fi
        exec "$PLASMASIM_EXECUTABLE" "$2" -verify_directory "$3"' \
      _ "$plasmasim_threads" "$plasmasim_flag" "$plasmasim_dir" \
      > "runs/logs/$(basename "$plasmasim_dir").log" 2>&1
    tail -16 "runs/logs/$(basename "$plasmasim_dir").log"
  done
done
