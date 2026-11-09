#!/usr/bin/env bash
# Login-side controller; each MPI payload receives a fresh Slurm launch.
set -euo pipefail
[[ $# == 2 ]] || { echo "usage: $0 <visible-partition> <new-output-prefix>" >&2; exit 2; }
export PLASMASIM_ROOT
PLASMASIM_ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
cd "$PLASMASIM_ROOT"
export PLASMASIM_EXECUTABLE=${PLASMASIM_EXECUTABLE:-./build/plasmasim}
source scripts/kudpc_env.sh
hostname
module list
spartition
qgroup
plasmasim_queue=$1
plasmasim_prefix=$2
[[ ! -e "$plasmasim_prefix" ]] || { echo "choose a new output prefix" >&2; exit 2; }
mkdir -p "$plasmasim_prefix" runs/logs
tssrun -p "$plasmasim_queue" -t 0:10:00 --rsc p=1:t=1:c=1 \
  bash -lc 'cd "$PLASMASIM_ROOT" && set -e
    .venv/bin/python -m unittest discover -s tests -p test_geometry.py -v
    .venv/bin/python scripts/make_geometry.py cases/geometry/objects.toml "$1/objects.msh" --quiet
    .venv/bin/python scripts/make_geometry.py cases/geometry/obj.toml "$1/obj.msh" --quiet' \
  _ "$plasmasim_prefix" > "$plasmasim_prefix/prepare.log" 2>&1
launch() {
  local ranks=$1 threads=$2 name=$3
  shift 3
  tssrun -p "$plasmasim_queue" -t 0:10:00 --rsc "p=$ranks:t=$threads:c=$threads" \
    bash -lc 'cd "$PLASMASIM_ROOT" && source scripts/kudpc_env.sh && export OMP_NUM_THREADS=$1 && shift && exec "$PLASMASIM_EXECUTABLE" "$@"' \
    _ "$threads" "$@" -output "$plasmasim_prefix/$name" > "$plasmasim_prefix/$name.log" 2>&1
}
for pair in 1:1 2:2 4:2; do
  launch "${pair%:*}" "${pair#*:}" "mixed_${pair/:/x}" \
    -options_file cases/geometry/charging.opts -mesh "$plasmasim_prefix/objects.msh" \
    -steps 12 -checkpoint_every 6
done
launch 2 2 restart -restart "$plasmasim_prefix/mixed_4x2/state_00000006.h5" \
  -steps 12 -balance_every 4 -ksp_rtol 1e-11
launch 4 2 mesh_reuse -options_file cases/geometry/charging.opts \
  -mesh_state "$plasmasim_prefix/mixed_1x1/state_00000012.h5" -steps 12
launch 2 2 obj -options_file cases/geometry/charging.opts -mesh "$plasmasim_prefix/obj.msh" -steps 12
tssrun -p "$plasmasim_queue" -t 0:05:00 --rsc p=1:t=1:c=1 \
  bash -lc 'cd "$PLASMASIM_ROOT" && set -e
    .venv/bin/python scripts/compare_states.py "$1/mixed_1x1/state_00000012.h5" \
      "$1/mixed_2x2/state_00000012.h5" "$1/mixed_4x2/state_00000012.h5" \
      "$1/restart/state_00000012.h5" "$1/mesh_reuse/state_00000012.h5" \
      --json "$1/rank_restart_comparison.json"
    .venv/bin/python tests/check_geometry_charging.py "$1"
    ' _ "$plasmasim_prefix" > "$plasmasim_prefix/comparison.log" 2>&1
