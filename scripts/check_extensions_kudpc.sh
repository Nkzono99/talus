#!/usr/bin/env bash
# Login-side controller: each executable gets a fresh Slurm MPI launch.
set -euo pipefail
if [[ $# -lt 1 || $# -gt 2 ]]; then
  echo "usage: bash scripts/check_extensions_kudpc.sh <visible-partition> [new-output-prefix=runs/es_verify]" >&2
  exit 2
fi
export PLASMASIM_ROOT
PLASMASIM_ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
cd "$PLASMASIM_ROOT"
source scripts/kudpc_env.sh
hostname
module list
spartition
qgroup
plasmasim_prefix=${2:-runs/es_verify}
mkdir -p runs/logs
for plasmasim_ranks in 1 2 4; do
  tssrun -p "$1" -t 0:10:00 --rsc "p=$plasmasim_ranks:t=1:c=1" \
    bash -lc 'cd "$PLASMASIM_ROOT" && source scripts/kudpc_env.sh && exec ./build/plasmasim -verify_extensions -verify_directory "$1"' \
    _ "$plasmasim_prefix$plasmasim_ranks" 2>&1 | tee "runs/logs/$(basename "$plasmasim_prefix")$plasmasim_ranks.log"
done
tssrun -p "$1" -t 0:05:00 --rsc p=1:t=1:c=1 \
  bash -lc 'cd "$PLASMASIM_ROOT" && set -e
    for directory in "$1" "$2" "$3"; do
      .venv/bin/python scripts/compare_states.py "$directory/state/continuous.h5" \
        "$directory/state/same_ranks.h5" "$directory/state/changed_ranks.h5" \
        --json "$directory/restart_comparison.json"
    done
    .venv/bin/python scripts/compare_states.py "$1/state/continuous.h5" \
      "$2/state/continuous.h5" "$3/state/continuous.h5" \
      --json "$4/rank_comparison.json"' \
  _ "${plasmasim_prefix}1" "${plasmasim_prefix}2" "${plasmasim_prefix}4" "${plasmasim_prefix}_results"
