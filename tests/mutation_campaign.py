#!/usr/bin/env python3
"""Rebuild one private-tree mutant at a time and record the rejecting check.

With --kudpc this process only edits small sources and controls sbatch. Builds
and each MPI invocation run in distinct srun --mpi=pmi2 steps on SysB.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import socket
import subprocess
import sys
import time

from physics_mutants import MUTANTS

SUITES = {
    "case": ("-verify_case", "CASE VERIFICATIONS PASSED"),
    "averages": ("-verify_averages", "EMA VERIFICATIONS PASSED"),
    "physics": ("-verify_physics", "PASS analytic_physics"),
    "verify": ("-verify", "ALL VERIFICATIONS PASSED"),
    "extensions": ("-verify_extensions", "PHYSICS EXTENSION VERIFICATIONS PASSED"),
    "conduction": ("-verify_conduction", "CONDUCTION VERIFICATIONS PASSED"),
    "external": ("-verify_external", "EXTERNAL FIELD VERIFICATIONS PASSED"),
    "defects": ("-verify_defects", "PASS trapped"),
    "shadowing": ("-verify_shadowing", "PASS shadow"),
    "floating": ("-verify_floating", "PASS floating"),
    "weights": ("-verify_weights", "WEIGHT VERIFICATIONS PASSED"),
    "hybrid": ("-verify_hybrid", "HYBRID VERIFICATIONS PASSED"),
    "sheath": ("-verify_sheath", "SHEATH VERIFICATIONS PASSED"),
    "io": ("-verify_io", "PASS parallel_HDF5"),
    "ranks": ("-verify", "ALL VERIFICATIONS PASSED"),
    "extensions_ranks": ("-verify_extensions", "PHYSICS EXTENSION VERIFICATIONS PASSED"),
    "external_ranks": ("-verify_external", "EXTERNAL FIELD VERIFICATIONS PASSED"),
    "solver": (None, "PASS node_solver"),
    "exchange": (None, "PASS exchanges"),
    "terrain": (None, "OK"),
    "builtin": (None, "OK"),
}
RANKS = {"hybrid": 2, "io": 2, "ranks": 4, "extensions_ranks": 4, "external_ranks": 4, "solver": 4, "exchange": 4}  # the others run on one
PROGRAMS = {"solver": "node_solver_test", "exchange": "exchange_test"}  # instead of talus


def rejecting_check(log):
    # A unittest ERROR alone could be a missing dependency or an import/runner
    # failure. Require a failed assertion/test or the solver's explicit guard.
    for line in log.splitlines():
        if re.search(r"talus rank \d+:|AssertionError|^FAIL:|Verification failed|verification failed", line):
            return line
    return None


def validate(source):
    problems = []
    for mid, mutant in MUTANTS.items():
        for file, old, _ in mutant["edits"]:
            count = (source / file).read_text().count(old)
            if count != 1:
                problems.append(f"{mid}: {file}: replacement occurs {count} times")
    if problems:
        raise RuntimeError("\n".join(problems))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--work", type=Path)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--kudpc", action="store_true")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--only", nargs="+", choices=list(MUTANTS))
    parser.add_argument("--mpiexec", default="mpiexec")
    parser.add_argument("--sheath-model", type=Path, help="source tree; without it the sheath mutants are left out")
    args = parser.parse_args()
    source = args.source.resolve()
    validate(source)
    print(f"Validated {len(MUTANTS)} exact, current-tree mutations", flush=True)
    if args.check:
        return 0
    if args.sheath_model is None:
        SUITES.pop("sheath")
        selected = [mid for mid in args.only or MUTANTS if MUTANTS[mid]["suite"] != "sheath"]
        left_out = len(args.only or MUTANTS) - len(selected)
        if left_out:
            print(f"Without --sheath-model: {left_out} sheath mutants are not tested", flush=True)
        if not selected:
            parser.error("--sheath-model is required for the selected mutants")
        args.only = selected
    if args.work is None or not 1 <= args.jobs <= 16:
        parser.error("--work (new private directory) and --jobs 1..16 required")
    if not args.kudpc and socket.gethostname().startswith(("gardenia", "camphor", "laurel", "cinnamon", "hpcfs")) and not os.environ.get("SLURM_JOB_ID"):
        parser.error("Use --kudpc on this login node")
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    private = work / "source"
    private.mkdir()
    # Never copy .git, builds, outputs or another session's manuscript. These
    # sources are frozen before any mutant; the user's working tree is read-only.
    for name in ("src", "include", "third_party", "scripts", "tests", "talus", "tools", "cases", "schemas", "docs"):
        shutil.copytree(source / name, private / name,
                        ignore=shutil.ignore_patterns("__pycache__", "*.pyc", ".git"))
    for name in ("CMakeLists.txt", "pyproject.toml"):
        shutil.copyfile(source / name, private / name)
    pristine = {file: (private / file).read_bytes()
                for mutant in MUTANTS.values() for file, _, _ in mutant["edits"]}
    manifest = {str(p.relative_to(private)): hashlib.sha256(p.read_bytes()).hexdigest()
                for p in sorted(private.rglob("*")) if p.is_file()}
    (work / "source_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    build = work / "build"
    runner = source / "scripts/kudpc_check_job.py"
    results = []

    def run(name, command, ranks=1, threads=1):
        directory = work / "runs" / name
        directory.mkdir(parents=True, exist_ok=False)
        if args.kudpc:
            cmd = [sys.executable, str(runner), "--workdir", str(directory), "--minutes", "10",
                   "--ranks", str(ranks), "--threads", str(threads), "--", *map(str, command)]
        else:
            cmd = list(map(str, command))
            if ranks > 1 or "-verify" in " ".join(cmd):
                cmd = [args.mpiexec, "-n", str(ranks), *cmd]
        begin = time.monotonic()
        env = dict(os.environ, OMP_NUM_THREADS=str(threads), PYTHONDONTWRITEBYTECODE="1")
        env["PYTHONPATH"] = str(private) + os.pathsep + env.get("PYTHONPATH", "")
        env["TALUS_CASE_TOOL"] = str(build / "talus-case")  # Python suites resolve cases with this build
        with (directory / "log.txt").open("w") as stream:
            result = subprocess.run(cmd, cwd=directory, env=env, stdout=stream, stderr=subprocess.STDOUT)
        log = (directory / "log.txt").read_text()
        entry = dict(name=name, command=cmd, returncode=result.returncode,
                     seconds=time.monotonic() - begin, log=str(directory / "log.txt"),
                     job_ids=re.findall(r"KUDPC job (\d+)", log))
        (directory / "result.json").write_text(json.dumps(entry, indent=2) + "\n")
        return entry, log

    def compile_tree(name, configure=False):
        if configure:
            record, log = run(name + "-configure", ["cmake", "-S", private, "-B", build,
                             "-DCMAKE_CXX_COMPILER=mpiicpx" if args.kudpc else "-DCMAKE_BUILD_TYPE=Release",
                             "-DCMAKE_BUILD_TYPE=Release", f"-DPython3_EXECUTABLE={sys.executable}",
                             f"-DTALUS_SHEATH_MODEL={args.sheath_model.resolve() if args.sheath_model else ''}"],
                             threads=args.jobs)
            if record["returncode"]:
                raise RuntimeError("Configure failed: " + record["log"])
        record, log = run(name + "-build", ["cmake", "--build", build, "--target", "talus", "talus-case", *PROGRAMS.values(), "-j", args.jobs], threads=args.jobs)
        if record["returncode"]:
            raise RuntimeError("Build failed (not a kill): " + record["log"])

    def test(mid, suite):
        flag, marker = SUITES[suite]
        if suite in ("terrain", "builtin"):
            command = [sys.executable, "-m", "unittest", "discover", "-s", private / "tests", "-p", f"test_{suite}.py", "-v"]
        else:
            command = [build / PROGRAMS[suite]] if suite in PROGRAMS else [build / "talus", flag]
        record, log = run(mid + "-" + suite, command, ranks=RANKS.get(suite, 1),
                          threads=4 if suite == "hybrid" else 1)
        # Aborts caused by assertions/explicit runtime guards count; build,
        # launcher, signal, timeout and missing-PASS failures remain ERROR.
        record["passed"] = record["returncode"] == 0 and marker in log
        record["rejecting_check"] = rejecting_check(log)
        return record

    compile_tree("BASE", configure=True)
    baseline = [test("BASE", suite) for suite in SUITES]
    (work / "baseline.json").write_text(json.dumps(baseline, indent=2) + "\n")
    if not all(entry["passed"] for entry in baseline):
        raise RuntimeError("Baseline did not pass all suites; see baseline.json")
    previous = set()
    for mid in args.only or MUTANTS:
        mutant = MUTANTS[mid]
        for file in previous:
            (private / file).write_bytes(pristine[file]) # fresh mtime forces incremental rebuild
        previous = {file for file, _, _ in mutant["edits"]}
        for file, old, new in mutant["edits"]:
            path = private / file
            text = path.read_text()
            if text.count(old) != 1:
                raise RuntimeError(f"{mid} private replacement mismatch")
            path.write_text(text.replace(old, new))
        compile_tree(mid)
        checks = []
        status = "survived"
        order = [mutant["suite"], *(s for s in SUITES if s != mutant["suite"])]
        for suite in order:
            entry = test(mid, suite)
            checks.append(entry)
            if not entry["passed"]:
                status = "killed" if entry["returncode"] != 0 and entry["rejecting_check"] else "ERROR"
                break
        row = dict(id=mid, description=mutant["description"], control=mutant["control"],
                   status=status, checks=checks)
        results.append(row)
        (work / "results.json").write_text(json.dumps(results, indent=2) + "\n")
        print(mid, status, checks[-1].get("rejecting_check"), flush=True)
        if status == "ERROR":
            raise RuntimeError("Infrastructure or unclassified runtime failure; not counted as a kill")
    for file in previous:
        (private / file).write_bytes(pristine[file])
    compile_tree("RESTORED")
    restored = test("RESTORED", "physics")
    (work / "restored.json").write_text(json.dumps(restored, indent=2) + "\n")
    if not restored["passed"]:
        raise RuntimeError("Restored baseline failed")
    return 0 if all(row["status"] == "killed" for row in results) else 1


if __name__ == "__main__":
    sys.exit(main())
