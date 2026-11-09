#!/usr/bin/env bash
# Serial control and exterior allocation comparison. Run after the main benchmark.
set -euo pipefail
[[ $# == 2 ]] || { echo "usage: $0 <visible-partition> <existing-benchmark-prefix>" >&2; exit 2; }
export PLASMASIM_ROOT
PLASMASIM_ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
cd "$PLASMASIM_ROOT"
source scripts/kudpc_env.sh
hostname
module list
spartition
qgroup
for repeat in 1 2; do
  name="${2}_1x1_$repeat"
  tssrun -p "$1" -t 0:10:00 --rsc p=1:t=1:c=1 \
    bash -lc 'cd "$PLASMASIM_ROOT" && source scripts/kudpc_env.sh && export OMP_NUM_THREADS=1 && exec ./build-hybrid/plasmasim -n 24 -ppc 16 -steps 10 -dt .001 -balance_every 0 -output "$1"' \
    _ "$name" > "runs/logs/$(basename "$name").log" 2>&1
done
for mode in false true; do
  name="${2}_mesh_bem_$mode"
  tssrun -p "$1" -t 0:10:00 --rsc p=2:t=4:c=4 \
    bash -lc 'cd "$PLASMASIM_ROOT" && source scripts/kudpc_env.sh && export OMP_NUM_THREADS=4 && exec ./build-hybrid/plasmasim -n 12 -ppc 0 -steps 0 -free_space true -bem_matrix_free "$1" -balance_initial false -output "$2"' \
    _ "$mode" "$name" > "runs/logs/$(basename "$name").log" 2>&1
done
tssrun -p "$1" -t 0:05:00 --rsc p=2:t=4:c=4 \
  bash -lc 'cd "$PLASMASIM_ROOT" && source scripts/kudpc_env.sh && export OMP_NUM_THREADS=4 OMP_DISPLAY_AFFINITY=TRUE && exec ./build-hybrid/plasmasim -verify_hybrid' \
  > "runs/logs/$(basename "$2")_affinity.log" 2>&1
tssrun -p "$1" -t 0:05:00 --rsc p=1:t=1:c=1 \
  bash -lc 'cd "$PLASMASIM_ROOT" && set -e
    .venv/bin/python scripts/summarize_hybrid.py "$1" --json "$1/results.json"
    .venv/bin/python scripts/compare_states.py "${1}_1x8_1/state_00000010.h5" \
      "${1}_2x4_1/state_00000010.h5" "${1}_4x2_1/state_00000010.h5" \
      "${1}_8x1_1/state_00000010.h5" "${1}_1x1_1/state_00000010.h5" \
      --json "$1/state_comparison.json"' _ "$2" \
  > "runs/logs/$(basename "$2")_analysis.log" 2>&1
