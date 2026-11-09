#!/usr/bin/env python3
"""CTest launcher: local MPI, or scheduler-only orchestration on KUDPC login nodes."""
import argparse
import os
from pathlib import Path
import shlex
import socket
import subprocess
import sys

parser = argparse.ArgumentParser()
parser.add_argument("--ranks", type=int, default=1)
parser.add_argument("--threads", type=int, default=1)
parser.add_argument("--minutes", type=int, default=20)
parser.add_argument("--workdir", type=Path, required=True)
parser.add_argument("--mpi", action="store_true")
parser.add_argument("--mpiexec", default="mpiexec")
parser.add_argument("command", nargs=argparse.REMAINDER)
args = parser.parse_args()
command = args.command[1:] if args.command[:1] == ["--"] else args.command
args.workdir.mkdir(parents=True, exist_ok=True)
env = dict(os.environ, OMP_NUM_THREADS=str(args.threads), OMP_DYNAMIC="FALSE",
           OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1",
           MPLBACKEND="Agg", MPLCONFIGDIR=str(args.workdir / "matplotlib"))
if os.environ.get("PLASMASIM_CHECK_SCHEDULER") == "kudpc":
    command = [sys.executable, str(Path(__file__).resolve().parents[1] / "scripts/kudpc_check_job.py"),
               "--ranks", str(args.ranks), "--threads", str(args.threads), "--minutes", str(args.minutes),
               "--workdir", str(args.workdir), "--", *command]
else:
    if socket.gethostname().startswith(("gardenia", "camphor", "laurel", "cinnamon", "hpcfs")) and not os.environ.get("SLURM_JOB_ID"):
        sys.exit("Use scripts/check_all_kudpc.sh: payload execution on a KUDPC login node is disabled")
    if args.mpi:
        command = [*shlex.split(args.mpiexec), "-n", str(args.ranks), *command]
sys.exit(subprocess.call(command, cwd=args.workdir, env=env))
