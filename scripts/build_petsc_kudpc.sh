#!/usr/bin/env bash
# Compute-node usage: bash scripts/build_petsc_kudpc.sh WORK_DIR INSTALL_PREFIX [JOBS]
# Submit with p=1:t=JOBS:c=JOBS; see docs/performance.md.
set -euo pipefail
if [[ $# -lt 2 || $# -gt 3 ]]; then
  echo "usage: $0 WORK_DIR INSTALL_PREFIX [JOBS]" >&2
  exit 2
fi
if [[ -z ${SLURM_JOB_ID:-} ]]; then
  echo "Run the PETSc build on a compute node through tssrun or sbatch+srun" >&2
  exit 2
fi
work=$(realpath -m "$1")
prefix=$(realpath -m "$2")
jobs=${3:-8}
[[ $jobs =~ ^[1-9][0-9]*$ ]] || { echo "JOBS must be a positive integer" >&2; exit 2; }
[[ ! -e $prefix/lib/libpetsc.so ]] || { echo "PETSc already installed at $prefix" >&2; exit 2; }
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$script_dir/kudpc_env.sh"
module unload petsc
module list
archive=${PETSC_TARBALL:-/opt/system/app/petsc/3.22.4/src/petsc-3.22.4.tar.gz}
[[ -r $archive ]] || { echo "Cannot read PETSc archive: $archive" >&2; exit 2; }
mkdir -p "$work"
cd "$work"
if [[ ! -d petsc-3.22.4 ]]; then tar -xzf "$archive"; fi
cd petsc-3.22.4
export PETSC_DIR=$PWD PETSC_ARCH=arch-plasmasim-opt
# PETSc configure runs one-rank MPI probes. Hydra must fork within this
# allocation, rather than trying to bootstrap a nested Slurm allocation.
export I_MPI_HYDRA_BOOTSTRAP=fork
unset PMI_FD PMI_RANK PMI_SIZE PMI_JOBID PMI_SPAWNED PMI_KVSNAME
python3 ./configure --prefix="$prefix" --with-cc=mpiicx --with-cxx=mpiicpx --with-fc=0 \
  --with-debugging=0 COPTFLAGS="-O3 -fp-model=precise" CXXOPTFLAGS="-O3 -fp-model=precise" \
  --with-blaslapack-lib=-lopenblas --with-x=0 --with-shared-libraries=1 --with-make-np="$jobs"
make PETSC_DIR="$PETSC_DIR" PETSC_ARCH="$PETSC_ARCH" all
make PETSC_DIR="$PETSC_DIR" PETSC_ARCH="$PETSC_ARCH" install
echo "Configure plasmasim with -DPETSC_DIR=$prefix (leave PETSC_ARCH empty for this installation)."
echo "Runtime: prepend $prefix/lib to LD_LIBRARY_PATH."
