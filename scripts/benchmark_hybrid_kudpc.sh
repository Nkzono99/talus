#!/usr/bin/env bash
# Short fixed-problem, fixed-total-core comparison; repeat sequentially.
set -euo pipefail
[[ $# == 2 ]] || { echo "usage: $0 <visible-partition> <new-output-prefix>" >&2; exit 2; }
export TALUS_ROOT
TALUS_ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
cd "$TALUS_ROOT"
source scripts/kudpc_env.sh
hostname
module list
spartition
qgroup
talus_queue=$1
talus_prefix=$2
for repeat in 1 2; do
  for pair in 1:8 2:4 4:2 8:1; do
    ranks=${pair%:*}
    threads=${pair#*:}
    name="${talus_prefix}_${ranks}x${threads}_$repeat"
    tssrun -p "$talus_queue" -t 0:10:00 --rsc "p=$ranks:t=$threads:c=$threads" \
      bash -lc 'cd "$TALUS_ROOT" && source scripts/kudpc_env.sh && export OMP_NUM_THREADS=$1 && exec ./build-hybrid/talus -n 24 -ppc 16 -steps 10 -dt .001 -balance_every 0 -output "$2"' \
      _ "$threads" "$name" > "runs/logs/$(basename "$name").log" 2>&1
  done
done
for distributed in false true; do
  name="${talus_prefix}_mesh_$distributed"
  tssrun -p "$talus_queue" -t 0:10:00 --rsc p=4:t=2:c=2 \
    bash -lc 'cd "$TALUS_ROOT" && source scripts/kudpc_env.sh && export OMP_NUM_THREADS=2 && exec ./build-hybrid/talus -n 40 -ppc 0 -steps 0 -balance_initial false -distributed_mesh "$1" -output "$2"' \
    _ "$distributed" "$name" > "runs/logs/$(basename "$name").log" 2>&1
done
