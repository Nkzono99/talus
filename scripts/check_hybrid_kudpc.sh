#!/usr/bin/env bash
# Login-side controller. Every MPI executable has a fresh Slurm job step.
set -euo pipefail
if [[ $# -lt 1 || $# -gt 2 ]]; then
  echo "usage: bash scripts/check_hybrid_kudpc.sh <visible-partition> [new-output-prefix]" >&2
  exit 2
fi
export TALUS_ROOT
TALUS_ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
cd "$TALUS_ROOT"
export TALUS_EXECUTABLE=${TALUS_EXECUTABLE:-./build-hybrid/talus}
source scripts/kudpc_env.sh
hostname
module list
spartition
qgroup
talus_prefix=${2:-runs/hybrid_verify}
mkdir -p runs/logs
for talus_pair in 1:1 2:4 4:2; do
  talus_ranks=${talus_pair%:*}
  talus_threads=${talus_pair#*:}
  for talus_suite in hybrid extensions baseline; do
    talus_dir="${talus_prefix}_${talus_ranks}x${talus_threads}_${talus_suite}"
    talus_flag=-verify_$talus_suite
    [[ $talus_suite != baseline ]] || talus_flag=-verify
    tssrun -p "$1" -t 0:10:00 --rsc "p=$talus_ranks:t=$talus_threads:c=$talus_threads" \
      bash -lc 'cd "$TALUS_ROOT" && source scripts/kudpc_env.sh && export OMP_NUM_THREADS=$1
        if [[ $2 == -verify_hybrid ]]; then exec "$TALUS_EXECUTABLE" "$2"; fi
        exec "$TALUS_EXECUTABLE" "$2" -verify_directory "$3"' \
      _ "$talus_threads" "$talus_flag" "$talus_dir" \
      > "runs/logs/$(basename "$talus_dir").log" 2>&1
    tail -16 "runs/logs/$(basename "$talus_dir").log"
  done
done
