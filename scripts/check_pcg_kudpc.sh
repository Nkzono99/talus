#!/usr/bin/env bash
# Login-side controller; compilation is a separate compute-node step.
set -euo pipefail
[[ $# == 2 ]] || { echo "usage: $0 <visible-partition> <new-output-prefix>" >&2; exit 2; }
export PLASMASIM_ROOT
PLASMASIM_ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
cd "$PLASMASIM_ROOT"
export PLASMASIM_EXECUTABLE=./build-pcg/plasmasim
source scripts/kudpc_env.sh
hostname
module list
spartition
qgroup
plasmasim_queue=$1
plasmasim_prefix=$2
tssrun -p "$plasmasim_queue" -t 0:05:00 --rsc p=1:t=4:c=4 \
  bash -lc 'cd "$PLASMASIM_ROOT" && source scripts/kudpc_env.sh && export OMP_NUM_THREADS=4
    set -e
    ctest --test-dir build-pcg -R "^pcg_random_" --output-on-failure
    ./build-pcg/pcg64_upstream_test > "$1"
    diff -u third_party/pcg-cpp/test-high/expected/check-pcg64.out "$1"' \
  _ "${plasmasim_prefix}_upstream.out" > "runs/logs/$(basename "$plasmasim_prefix")_unit.log" 2>&1
bash scripts/check_hybrid_kudpc.sh "$plasmasim_queue" "${plasmasim_prefix}_suite"
bash scripts/check_hybrid_states_kudpc.sh "$plasmasim_queue" "${plasmasim_prefix}_states"
bash scripts/check_pcg_checkpoint_kudpc.sh "$plasmasim_queue" \
  "${plasmasim_prefix}_states_driven_2x4/state_00000006.h5" "${plasmasim_prefix}_schema"
