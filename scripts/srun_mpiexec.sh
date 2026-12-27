#!/usr/bin/env bash
# mpiexec stand-in for CTest inside one Slurm allocation: srun_mpiexec.sh -n RANKS COMMAND...
# Every MPI test is an exact job step, so concurrent tests do not share cores.
# tests/run_check.py sets OMP_NUM_THREADS.
exec srun --mpi=pmi2 --kill-on-bad-exit=1 --exact --cpu-bind=cores -c "${OMP_NUM_THREADS:-1}" "$@"
