#!/usr/bin/env python3
"""Scheduler controller only: each payload gets one bounded batch allocation.

TALUS_KUDPC_SYSTEM (SysA, SysB or SysC; default SysB) and TALUS_KUDPC_PARTITION choose where.
"""
import argparse
import datetime
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile
import time


PARTITIONS = {"SysA": "gr10451a", "SysB": "gr20001b", "SysC": "gr20001c"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ranks", type=int, default=1)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--minutes", type=int, default=20)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    command = args.command[1:] if args.command[:1] == ["--"] else args.command
    if not command or min(args.ranks, args.threads) < 1 or args.ranks * args.threads > 16 or not 1 <= args.minutes <= 60:
        parser.error("command, 1..16 physical cores and 1..60 minutes are required")
    system = os.environ.get("TALUS_KUDPC_SYSTEM", "SysB")
    if system not in PARTITIONS:
        parser.error("TALUS_KUDPC_SYSTEM must be SysA, SysB or SysC")
    partition = os.environ.get("TALUS_KUDPC_PARTITION", PARTITIONS[system])
    work = args.workdir.resolve()
    work.mkdir(parents=True, exist_ok=True)
    logdir = Path(tempfile.mkdtemp(prefix="job-", dir=work))
    repo = Path(__file__).resolve().parents[1]
    payload = logdir / "payload.sh"
    # Input is shell-quoted, not JSON-escaped. A single srun is the MPI launcher;
    # each executable (including serial MPI tests) gets a fresh PMI job step.
    payload.write_text("#!/usr/bin/env bash\nset -euo pipefail\n"
                       + f"export TALUS_KUDPC_SYSTEM={system}\n"
                       + "source " + shlex.quote(str(repo / "scripts/kudpc_env.sh")) + "\n"
                       + "export SLURM_CONF=/etc/slurm/slurm.conf\n"
                       + f"export OMP_NUM_THREADS={args.threads}\n"
                       + 'export PYTHONDONTWRITEBYTECODE=1\n'
                       + 'if [[ -n "${PETSC_DIR:-}" ]]; then export LD_LIBRARY_PATH="$PETSC_DIR/lib:${LD_LIBRARY_PATH:-}"; fi\n'
                       + "exec " + shlex.join(command) + "\n")
    batch = logdir / "batch.sh"
    status = logdir / "exit.status"
    batch.write_text("#!/usr/bin/env bash\nset -uo pipefail\n"
                     + "cd " + shlex.quote(str(work)) + "\n"
                     + "srun --mpi=pmi2 bash " + shlex.quote(str(payload)) + "\n"
                     + 'rc=$?\nprintf "%d\\n" "$rc" > ' + shlex.quote(str(status) + ".tmp") + "\n"
                     + "mv " + shlex.quote(str(status) + ".tmp") + " " + shlex.quote(str(status)) + '\nexit "$rc"\n')
    submit = ["sbatch", "--parsable", "-p", partition, "-t", f"0:{args.minutes}:00",
              "--rsc", f"p={args.ranks}:t={args.threads}:c={args.threads}",
              "-J", "talus-check", "-o", str(logdir / "output.log"), str(batch)]
    env = dict(os.environ, SLURM_CONF=f"/etc/slurm/sys{system[-1]}/slurm.conf")
    record = dict(command=command, submit=submit, start=datetime.datetime.now().isoformat(),
                  physical_cores=args.ranks * args.threads)
    (logdir / "job.json").write_text(json.dumps(record, indent=2) + "\n")
    result = subprocess.run(submit, cwd=work, env=env, text=True, capture_output=True)
    job_id = result.stdout.strip().split(";")[0]
    record.update(job_id=job_id, stderr=result.stderr, submit_returncode=result.returncode)
    (logdir / "job.json").write_text(json.dumps(record, indent=2) + "\n")
    rc = result.returncode
    if rc == 0:
        if not job_id.isdecimal():
            raise RuntimeError("Unrecognized sbatch job ID: " + repr(result.stdout))
        # A durable batch result avoids sbatch --wait's exponential completion
        # polling delay. Read one tiny status file every two seconds; query the
        # scheduler only every 30 s to detect cancellation/timeout/node failure.
        last_queue_check = time.monotonic()
        while not status.exists():
            time.sleep(2)
            if time.monotonic() - last_queue_check >= 30:
                last_queue_check = time.monotonic()
                queued = subprocess.run(["squeue", "-a", "-h", "-j", job_id, "-o", "%T"],
                                        env=env, text=True, capture_output=True)
                if queued.returncode == 0 and not queued.stdout.strip() and not status.exists():
                    print("Job disappeared without a batch exit status (timeout/cancel/node failure)", file=sys.stderr)
                    rc = 125
                    break
        if status.exists():
            rc = int(status.read_text().strip())
            # Keep sequential controllers within their advertised reservation
            # budget even while Slurm is still releasing a completed allocation.
            while True:
                queued = subprocess.run(["squeue", "-a", "-h", "-j", job_id, "-o", "%T"],
                                        env=env, text=True, capture_output=True)
                if queued.returncode != 0 or not queued.stdout.strip():
                    break
                time.sleep(5)
    record.update(returncode=rc, end=datetime.datetime.now().isoformat())
    (logdir / "job.json").write_text(json.dumps(record, indent=2) + "\n")
    print(f"KUDPC job {record['job_id']} ({args.ranks} x {args.threads}), {logdir}", flush=True)
    if (logdir / "output.log").exists():
        print((logdir / "output.log").read_text(), end="", flush=True)
    if result.stderr:
        print(result.stderr, file=sys.stderr)
    return rc


if __name__ == "__main__":
    sys.exit(main())
