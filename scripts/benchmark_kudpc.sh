#!/usr/bin/env bash
# Sequential, bounded strong-scaling sample. Does not claim multi-node scaling.
set -euo pipefail
if [[ $# != 1 ]]; then
  echo "usage: bash scripts/benchmark_kudpc.sh <visible-partition>" >&2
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
for talus_ranks in 1 2 4 8 16; do
  tssrun -p "$1" -t 0:10:00 --rsc "p=$talus_ranks:t=1:c=1" \
    bash -lc 'cd "$TALUS_ROOT" && source scripts/kudpc_env.sh && exec ./build/talus -n 24 -ppc 8 -steps 10 -dt 0.002 -output "$1"' \
    _ "runs/scale$talus_ranks" 2>&1 | tee "runs/logs/scale$talus_ranks.log"
done
