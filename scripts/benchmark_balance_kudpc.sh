#!/usr/bin/env bash
# Login-side controller. Numerical work and state comparison run on compute nodes.
set -euo pipefail
if [[ $# -lt 1 || $# -gt 3 ]]; then
  echo "usage: bash scripts/benchmark_balance_kudpc.sh <visible-partition> [ranks=16] [output-root=runs/lb_bench]" >&2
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
talus_ranks=${2:-16}
talus_output=${3:-runs/lb_bench}
mkdir -p "$talus_output"
# Each MPI program gets a fresh PMI launch. Do not run successive MPI_Init calls
# in the same srun bash payload. Inputs are identical; allocations may differ.
: > "$talus_output/solver.log"
for talus_case in off initial dynamic; do
  case "$talus_case" in
    off) talus_balance_args=(-balance_initial false -balance_every 0) ;;
    initial) talus_balance_args=(-balance_every 0) ;;
    dynamic) talus_balance_args=(-balance_initial false -balance_every 5) ;;
  esac
  tssrun -p "$1" -t 0:10:00 --rsc "p=$talus_ranks:t=1:c=1" \
    bash -lc 'cd "$TALUS_ROOT" && source scripts/kudpc_env.sh && exec ./build/talus -n 24 -ppc 8 -steps 30 -dt .002 -output "$1" "${@:2}"' \
    _ "$talus_output/$talus_case" "${talus_balance_args[@]}" 2>&1 | tee -a "$talus_output/solver.log"
done
tssrun -p "$1" -t 0:05:00 --rsc p=1:t=1:c=1 \
  bash -lc 'cd "$TALUS_ROOT" && exec python3 scripts/compare_outputs.py "$1/off" "$1/initial" "$1/dynamic" --json "$1/state_comparison.json"' \
  _ "$talus_output" 2>&1 | tee "$talus_output/comparison.log"
