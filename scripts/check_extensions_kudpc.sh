#!/usr/bin/env bash
# Login-side controller: each executable gets a fresh Slurm MPI launch.
set -euo pipefail
if [[ $# -lt 1 || $# -gt 2 ]]; then
  echo "usage: bash scripts/check_extensions_kudpc.sh <visible-partition> [new-output-prefix=runs/es_verify]" >&2
  exit 2
fi
export TALUS_ROOT
TALUS_ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
cd "$TALUS_ROOT"
source scripts/kudpc_env.sh
hostname
module list
spartition
qgroup
talus_prefix=${2:-runs/es_verify}
mkdir -p runs/logs
for talus_ranks in 1 2 4; do
  tssrun -p "$1" -t 0:10:00 --rsc "p=$talus_ranks:t=1:c=1" \
    bash -lc 'cd "$TALUS_ROOT" && source scripts/kudpc_env.sh && exec ./build/talus -verify_extensions -verify_directory "$1"' \
    _ "$talus_prefix$talus_ranks" 2>&1 | tee "runs/logs/$(basename "$talus_prefix")$talus_ranks.log"
done
tssrun -p "$1" -t 0:05:00 --rsc p=1:t=1:c=1 \
  bash -lc 'cd "$TALUS_ROOT" && set -e
    for directory in "$1" "$2" "$3"; do
      .venv/bin/python scripts/compare_states.py "$directory/state/continuous.h5" \
        "$directory/state/same_ranks.h5" "$directory/state/changed_ranks.h5" \
        --json "$directory/restart_comparison.json"
    done
    .venv/bin/python scripts/compare_states.py "$1/state/continuous.h5" \
      "$2/state/continuous.h5" "$3/state/continuous.h5" \
      --json "$4/rank_comparison.json"' \
  _ "${talus_prefix}1" "${talus_prefix}2" "${talus_prefix}4" "${talus_prefix}_results"
