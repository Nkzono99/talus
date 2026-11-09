#!/usr/bin/env bash
# Source this file; tested on KUDPC SysC with the modules listed below.
if ! type module >/dev/null 2>&1; then
  source /usr/share/Modules/init/bash
fi
if ! module is-loaded SysC >/dev/null 2>&1; then
  plasmasim_current_system=$(module -t list 2>&1 | awk '/^Sys[A-Z]/{print;exit}')
  if [[ -n "$plasmasim_current_system" ]]; then
    module switch "$plasmasim_current_system" SysC
  else
    module load SysC
  fi
fi
if ! module is-loaded PrgEnvIntel/2023 >/dev/null 2>&1; then
  plasmasim_current_prgenv=$(module -t list 2>&1 | awk '/^PrgEnv/{print;exit}')
  if [[ -n "$plasmasim_current_prgenv" ]]; then
    module switch "$plasmasim_current_prgenv" PrgEnvIntel/2023
  else
    module load PrgEnvIntel/2023
  fi
fi
module load petsc/3.22.4_intel-2023.2-impi
module load hdf5/1.12.2_intel-2023.2-impi
# The site h5pcc wrapper prints a stale include path; point CMake at the real prefix.
export HDF5_ROOT
HDF5_ROOT=$(dirname "$(dirname "$(command -v h5pcc)")")
# Site PETSc module sets CPATH but does not set PKG_CONFIG_PATH.
IFS=: read -r -a plasmasim_include_dirs <<< "${CPATH:-}"
for plasmasim_include in "${plasmasim_include_dirs[@]}"; do
  if [[ -f "$plasmasim_include/petscconf.h" && -f "$plasmasim_include/../lib/pkgconfig/PETSc.pc" ]]; then
    export PKG_CONFIG_PATH="$plasmasim_include/../lib/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}"
    break
  fi
done
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
export OMP_PLACES=${OMP_PLACES:-cores} OMP_PROC_BIND=${OMP_PROC_BIND:-close}
export OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset plasmasim_current_system plasmasim_current_prgenv plasmasim_include_dirs plasmasim_include
