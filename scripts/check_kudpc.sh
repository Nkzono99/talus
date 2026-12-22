#!/usr/bin/env bash
# Login-side controller: every numerical payload runs via tssrun.
set -euo pipefail
if [[ $# -lt 1 || $# -gt 2 ]]; then
  echo "usage: bash scripts/check_kudpc.sh <visible-partition> [output-prefix=runs/verify]" >&2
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
mkdir -p runs/logs
talus_prefix=${2:-runs/verify}
for talus_ranks in 1 2 4; do
  tssrun -p "$1" -t 0:10:00 --rsc "p=$talus_ranks:t=1:c=1" \
    bash -lc 'cd "$TALUS_ROOT" && source scripts/kudpc_env.sh && exec ./build/talus -verify -verify_directory "$1"' \
    _ "$talus_prefix$talus_ranks" 2>&1 | tee "runs/logs/$(basename "$talus_prefix")$talus_ranks.log"
done
tssrun -p "$1" -t 0:05:00 --rsc p=1:t=1:c=1 \
  bash -lc 'cd "$TALUS_ROOT" && set -e
    python3 scripts/compare_outputs.py "$1/io" "$2/io" "$3/io" --json "$4/rank_comparison.json"
    for directory in "$1" "$2" "$3"; do
      python3 scripts/compare_outputs.py "$directory/balance_before" "$directory/balance_after" --json "$directory/repartition_comparison.json"
      python3 scripts/compare_outputs.py "$directory/unbalanced" "$directory/balanced" --json "$directory/pic_comparison.json"
    done
    python3 scripts/compare_outputs.py "$1/balanced" "$2/balanced" "$3/balanced" --json "$4/balanced_rank_comparison.json"' \
  _ "${talus_prefix}1" "${talus_prefix}2" "${talus_prefix}4" "${talus_prefix}_results"
