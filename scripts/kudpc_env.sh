#!/usr/bin/env bash
# Source this file. Keeps the KUDPC system that is loaded (SysA, SysB and SysC were tested);
# TALUS_KUDPC_SYSTEM selects another one, and SysC is the fallback.
if ! type module >/dev/null 2>&1; then
  source /usr/share/Modules/init/bash
fi
talus_current_system=$(module -t list 2>&1 | awk '/^Sys[A-Z]/{print;exit}')
talus_system=${TALUS_KUDPC_SYSTEM:-${talus_current_system:-SysC}}
if [[ "$talus_current_system" != "$talus_system" ]]; then
  if [[ -n "$talus_current_system" ]]; then
    module switch "$talus_current_system" "$talus_system"
  else
    module load "$talus_system"
  fi
fi
if ! module is-loaded PrgEnvIntel/2023 >/dev/null 2>&1; then
  talus_current_prgenv=$(module -t list 2>&1 | awk '/^PrgEnv/{print;exit}')
  if [[ -n "$talus_current_prgenv" ]]; then
    module switch "$talus_current_prgenv" PrgEnvIntel/2023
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
IFS=: read -r -a talus_include_dirs <<< "${CPATH:-}"
for talus_include in "${talus_include_dirs[@]}"; do
  if [[ -f "$talus_include/petscconf.h" && -f "$talus_include/../lib/pkgconfig/PETSc.pc" ]]; then
    export PKG_CONFIG_PATH="$talus_include/../lib/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}"
    break
  fi
done
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
export OMP_PLACES=${OMP_PLACES:-cores} OMP_PROC_BIND=${OMP_PROC_BIND:-close}
export OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset talus_system talus_current_system talus_current_prgenv talus_include_dirs talus_include
