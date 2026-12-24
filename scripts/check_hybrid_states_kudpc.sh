#!/usr/bin/env bash
set -euo pipefail
[[ $# == 2 ]] || { echo "usage: $0 <visible-partition> <new-output-prefix>" >&2; exit 2; }
export TALUS_ROOT
TALUS_ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
cd "$TALUS_ROOT"
export TALUS_EXECUTABLE=${TALUS_EXECUTABLE:-./build-hybrid/talus}
source scripts/kudpc_env.sh
hostname
module list
spartition
qgroup
talus_queue=$1
talus_prefix=$2
launch() {
  local ranks=$1 threads=$2 name=$3
  shift 3
  tssrun -p "$talus_queue" -t 0:10:00 --rsc "p=$ranks:t=$threads:c=$threads" \
    bash -lc 'cd "$TALUS_ROOT" && source scripts/kudpc_env.sh && export OMP_NUM_THREADS=$1 && shift && exec "$TALUS_EXECUTABLE" "$@"' \
    _ "$threads" "$@" -output "${talus_prefix}_$name" > "runs/logs/$(basename "$talus_prefix")_$name.log" 2>&1
}
for pair in 2:1 2:4 4:2; do
  launch "${pair%:*}" "${pair#*:}" "driven_${pair/:/x}" \
    -options_file cases/driven_charging.opts -n 6 -steps 12 -checkpoint_every 6 -output_every 0 -balance_every 3
done
launch 2 4 root_mesh -options_file cases/driven_charging.opts -n 6 -steps 12 \
  -checkpoint_every 6 -output_every 0 -balance_every 3 -distributed_mesh false
launch 4 2 driven_restart -restart "${talus_prefix}_driven_2x4/state_00000006.h5" \
  -steps 12 -balance_every 3
launch 2 4 reused_mesh -options_file cases/driven_charging.opts \
  -mesh_state "${talus_prefix}_root_mesh/state_00000006.h5" -steps 12 -output_every 0 \
  -checkpoint_every 0 -balance_every 3
for pair in 2:4 4:2; do
  launch "${pair%:*}" "${pair#*:}" "periodic_${pair/:/x}" \
    -options_file cases/periodic.opts -n 4 -steps 8 -output_every 0 -checkpoint_every 4 -balance_every 2
done
launch 1 4 periodic_restart -restart "${talus_prefix}_periodic_2x4/state_00000004.h5" \
  -steps 8 -balance_every 2
launch 2 4 free -n 2 -ppc 4 -free_space true -bem_matrix_free true -steps 4 \
  -dt .002 -checkpoint_every 2 -balance_initial false -balance_every 0
launch 4 2 free_restart -restart "${talus_prefix}_free/state_00000002.h5" -steps 4 \
  -balance_every 0
# Legacy RNG compatibility/rejection is covered by check_pcg_kudpc.sh.
tssrun -p "$talus_queue" -t 0:05:00 --rsc p=1:t=1:c=1 \
  bash -lc 'cd "$TALUS_ROOT" && set -e
    prefix=$1
    .venv/bin/python scripts/compare_states.py "${prefix}_driven_2x1/state_00000012.h5" \
      "${prefix}_driven_2x4/state_00000012.h5" "${prefix}_driven_4x2/state_00000012.h5" \
      "${prefix}_root_mesh/state_00000012.h5" "${prefix}_driven_restart/state_00000012.h5" \
      "${prefix}_reused_mesh/state_00000012.h5" --json "${prefix}_results/driven.json"
    .venv/bin/python scripts/compare_states.py "${prefix}_periodic_2x4/state_00000008.h5" \
      "${prefix}_periodic_4x2/state_00000008.h5" "${prefix}_periodic_restart/state_00000008.h5" \
      --json "${prefix}_results/periodic.json"
    .venv/bin/python scripts/compare_states.py "${prefix}_free/state_00000004.h5" \
      "${prefix}_free_restart/state_00000004.h5" --json "${prefix}_results/free.json"
    ' _ "$talus_prefix" > "runs/logs/$(basename "$talus_prefix")_comparison.log" 2>&1
