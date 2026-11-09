#!/usr/bin/env bash
set -euo pipefail
[[ $# == 3 ]] || { echo "usage: $0 <visible-partition> <v2-checkpoint> <new-output-prefix>" >&2; exit 2; }
export PLASMASIM_ROOT
PLASMASIM_ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
cd "$PLASMASIM_ROOT"
source scripts/kudpc_env.sh
hostname
module list
spartition
qgroup
plasmasim_queue=$1
plasmasim_source=$2
plasmasim_prefix=$3
tssrun -p "$plasmasim_queue" -t 0:05:00 --rsc p=1:t=1:c=1 \
  bash -lc 'cd "$PLASMASIM_ROOT" && exec .venv/bin/python tests/checkpoint_rng_fixtures.py "$1" "$2"' \
  _ "$plasmasim_source" "$plasmasim_prefix" > "runs/logs/$(basename "$plasmasim_prefix")_prepare.log" 2>&1
for kind in legacy bad_algorithm bad_shape; do
  log="runs/logs/$(basename "$plasmasim_prefix")_$kind.log"
  if tssrun -p "$plasmasim_queue" -t 0:05:00 --rsc p=2:t=2:c=2 \
      bash -lc 'cd "$PLASMASIM_ROOT" && source scripts/kudpc_env.sh && export OMP_NUM_THREADS=2 && exec ./build-pcg/plasmasim -restart "$1" -steps 12 -output "$2"' \
      _ "$plasmasim_prefix/$kind.h5" "${plasmasim_prefix}_rejected_$kind" > "$log" 2>&1; then
    echo "ERROR: accepted $kind checkpoint" >&2
    exit 1
  fi
  case $kind in
    legacy) rg -q 'Restart requires PCG64 checkpoint schema v2' "$log" ;;
    bad_algorithm) rg -q 'Unsupported checkpoint random algorithm or stream mapping' "$log" ;;
    bad_shape) rg -q 'Dataset dimensions do not match schema: /particles/random_state' "$log" ;;
  esac
done
# Mesh reuse remains possible without importing old RNG/charge/particle state.
tssrun -p "$plasmasim_queue" -t 0:05:00 --rsc p=4:t=2:c=2 \
  bash -lc 'cd "$PLASMASIM_ROOT" && source scripts/kudpc_env.sh && export OMP_NUM_THREADS=2 && exec ./build-pcg/plasmasim -mesh_state "$1" -ppc 0 -steps 0 -output "$2"' \
  _ "$plasmasim_prefix/legacy.h5" "${plasmasim_prefix}_mesh_reuse" \
  > "runs/logs/$(basename "$plasmasim_prefix")_mesh_reuse.log" 2>&1
tssrun -p "$plasmasim_queue" -t 0:05:00 --rsc p=1:t=1:c=1 \
  bash -lc 'cd "$PLASMASIM_ROOT" && exec .venv/bin/python - "$1" "$2" <<'"'"'PY'"'"'
import sys
import h5py
import numpy as np
with h5py.File(sys.argv[1]) as original, h5py.File(sys.argv[2]) as fresh:
    assert fresh["run/schema_step_flags"][0] == 2
    assert fresh["particles/random_state"].shape == (0, 2)
    assert np.count_nonzero(fresh["cells/surface_load"][()]) == 0
    np.testing.assert_array_equal(original["cells/points"][()], fresh["cells/points"][()])
print("PCG CHECKPOINT REJECTION AND LEGACY MESH REUSE PASSED")
PY' _ "$plasmasim_prefix/legacy.h5" "${plasmasim_prefix}_mesh_reuse/state_00000000.h5" \
  > "runs/logs/$(basename "$plasmasim_prefix")_comparison.log" 2>&1
