#!/usr/bin/env bash
# Build one commit and run the whole CTest suite inside a single allocation (about 10 min on 32 cores).
#   sbatch -p PARTITION -t 0:40:00 --rsc p=32:t=1:c=1 -o LOG scripts/check_all_kudpc.sh REPOSITORY WORKDIR [COMMIT] [ctest options]
# COMMIT (default HEAD) is unpacked into WORKDIR, so edits in the repository do not leak into the run.
# TALUS_PYTHON: Python with numpy, h5py, matplotlib, jsonschema and gmsh. TALUS_FIXTURES, PETSC_DIR: optional.
# TALUS_SHEATH_MODEL: source tree of sheath-model, for the outer sheath and its tests; optional.
# TALUS_COTOCOA: source tree of CoToCoA, for [export] and its test; optional.
set -euo pipefail
usage="Usage: sbatch ... scripts/check_all_kudpc.sh REPOSITORY WORKDIR [COMMIT] [ctest options]"
repo=${1:?$usage}; work=${2:?$usage}; commit=${3:-HEAD}; shift $(( $# < 3 ? $# : 3 ))
[[ -n ${SLURM_JOB_ID:-} ]] || { echo "$usage" >&2; exit 2; }
sha=$(git -C "$repo" rev-parse --short=8 "$commit")
src=$work/$sha; build=$src/build; mkdir -p "$src"
git -C "$repo" archive "$sha" | tar x -C "$src"
petsc=${PETSC_DIR:-} # the module may set its own
source "$src/scripts/kudpc_env.sh"
[[ -z $petsc ]] || export PETSC_DIR=$petsc LD_LIBRARY_PATH="$petsc/lib:${LD_LIBRARY_PATH:-}"
export PYTHONDONTWRITEBYTECODE=1
# The tests start many job steps; their temporary files stay in WORKDIR.
export TMPDIR=$work/tmp.$SLURM_JOB_ID
mkdir -p "$TMPDIR"
trap 'rm -rf "$TMPDIR"' EXIT
echo "commit $sha on $(hostname), $SLURM_NTASKS cores"
cmake -S "$src" -B "$build" -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER=mpiicx -DCMAKE_CXX_COMPILER=mpiicpx \
  -DPython3_EXECUTABLE="${TALUS_PYTHON:-$(command -v python3)}" -DTALUS_PYTHON_FIXTURES="${TALUS_FIXTURES:-}" \
  -DMPIEXEC_EXECUTABLE="$src/scripts/srun_mpiexec.sh" \
  -DCMAKE_Fortran_COMPILER=ifx -DTALUS_SHEATH_MODEL="${TALUS_SHEATH_MODEL:-}" \
  -DTALUS_COTOCOA="${TALUS_COTOCOA:-}"
cmake --build "$build" -j"$SLURM_NTASKS"
cd "$build"
ctest -j $(( SLURM_NTASKS > 9 ? SLURM_NTASKS / 3 : 1 )) --output-on-failure --no-tests=error --timeout 1500 "$@"
