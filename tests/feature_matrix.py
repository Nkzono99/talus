#!/usr/bin/env python3
"""Run the program itself over combinations of features and compare runs that must agree.

Every other restart test calls the library; this one goes through the options, the time loop and the
files, where a feature can be forgotten for one of the others. The rows below cover every compatible
pair of feature levels. A pair that does not work together shows up as a difference between two runs
of the same physics, so no reference values are stored:

  restart   stop at an odd step and continue: every number of the state and of the logs, to the last bit
  scalar    -particle_simd false, and a state after every second step: to the last bit
  threads   2 threads: to round-off
  ranks     another number of ranks, with cells that move every three steps, and in half of the rows with
            groups of ranks that count as two nodes: to round-off
  measured  the same, but the cells move by the measured times; half of the rows

A triply periodic field has no reference potential, and its solution varies in the last digits from
run to run; those rows are compared to round-off throughout.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import itertools
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys

import h5py
import numpy as np

STEPS, STOP, DT = 14, 7, .02
SPHERE = """[domain]
box_min=[0.0,0.0,0.0]
box_max=[1.0,1.0,1.0]
periodic_axes=[{periodic}]
[mesh]
mode='auto'
surface_size=0.125
bulk_size=0.25
growth=1.3
[[mesh.parts]]
kind='sphere'
name='body'
generator='builtin'
center=[0.5,0.5,0.5]
radius=0.25
surface_model='conductor'
[fields]
floating_surfaces=['body']
"""

# Each factor maps a level to its options. An option may appear in one factor only.
DOMAIN = {
    "slab": ["-n", "4"],
    "slab_periodic": ["-n", "4", "-periodic", "1,1,0"],
    "plasma_box": ["-n", "4", "-dielectric", "false", "-surface_amplitude", "0"],
    "triply_periodic": ["-n", "4", "-dielectric", "false", "-surface_amplitude", "0", "-grading", "1",
                        "-periodic", "1,1,1", "-neutralizing_background", "true"],
    "free_space": ["-n", "4", "-free_space", "true"],
    "floating_sphere": ["sphere", ""],
    "floating_sphere_periodic": ["sphere", "'x','y'"],
}
SPECIES = {
    "equal": [],
    "volume_weights": ["-init_weight", "volume"],
    "drift": ["-species_0_drift", "0.4,-0.2,-0.5", "-species_0_temperature", "0.5,1,2"],
}
MAGNETIC = {"none": [], "oblique": ["-magnetic_field", "1.5,0.5,-2"]}
SURFACE = {  # {s} is the charging surface of the domain
    "absorb": [],
    "reflect": ["-surface_{s}_specular", "0.3", "-surface_{s}_diffuse", "0.3", "-surface_{s}_backscatter", "0.2",
                "-surface_{s}_energy_loss", "0.3"],
    "emit": ["-surface_{s}_emitted_species", "0", "-surface_{s}_photo_flux", "0.6", "-surface_{s}_photo_temperature", "0.2",
             "-surface_{s}_light_direction", "0.3,0.1,-1", "-surface_{s}_thermal_flux", "0.2",
             "-surface_{s}_thermal_temperature", "0.05"],
    "secondary": ["-surface_{s}_emitted_species", "0", "-surface_{s}_yield_max", "1.5", "-surface_{s}_yield_peak_energy", "1",
                  "-surface_{s}_secondary_temperature", "0.1", "-surface_{s}_specular", "0.4"],
}
INFLOW = {  # {t} is the open surface of the domain
    "none": [],
    "fixed_flux": ["-species_0_inflow_tags", "{t}", "-species_1_inflow_tags", "{t}"],
    "density_matched": ["-species_0_inflow_tags", "{t}", "-species_1_inflow_tags", "{t}", "-species_1_inflow_drift", "0,0,-0.1",
                        "-reservoir_{t}_mode", "density_matched", "-reservoir_{t}_layer_width", "0.4",
                        "-reservoir_{t}_tau", "0.5"],
}
WEIGHTS = {
    "none": [],
    "split": ["-weight_control", "split", "-weight_target_ppc", "16", "-weight_every", "2"],
    "split_merge": ["-weight_control", "split_merge", "-weight_target_ppc", "4", "-weight_max_ppc", "6", "-weight_every", "3",
                    "-weight_merge_max_ratio", "0"],
    "near_surface": ["-weight_control", "split", "-weight_target_ppc", "16", "-weight_surface_tags", "{s}",
                     "-weight_surface_distance", "0.2"],
}
CHARGING = {"1": [], "5": ["-surface_charging_factor", "5"]}
LEAKAGE = {"none": [], "leaky": ["-conductivity", "0.5", "-surface_conductivity", "0.2"]}
AVERAGES = {
    "none": [],
    "window": ["-surface_average_start", "0.05", "-surface_flux_filter", "true"],
    "window_reset": ["-surface_average_start", "0.02", "-surface_average_reset_every", "0.08"],
    "ema": ["-ema_tau", "0.1", "-ema_start", "0.03", "-ema_every", "3"],
}
SORT = {"0": [], "3": ["-particle_sort_every", "3"]}
FACTORS = {"domain": DOMAIN, "species": SPECIES, "magnetic": MAGNETIC, "surface": SURFACE, "inflow": INFLOW,
           "weights": WEIGHTS, "charging": CHARGING, "leakage": LEAKAGE, "averages": AVERAGES, "sort": SORT}
# Options that a restart takes again; it reads everything else from the state.
RESTARTED = ("-particle_sort_every",)


def compatible(row):
    """row: factor -> level, possibly partial."""
    domain, inflow = row.get("domain"), row.get("inflow", "none")
    surface, weights = row.get("surface", "absorb"), row.get("weights", "none")
    if row.get("leakage", "none") != "none" and domain not in (None, "slab", "slab_periodic", "free_space"):
        return False  # no dielectric
    if domain == "triply_periodic":  # no surface to charge, to emit from or to enter by
        return inflow == "none" and surface == "absorb" and weights != "near_surface" and row.get("charging", "1") == "1" \
            and row.get("averages", "none") in ("none", "ema")
    if domain == "plasma_box":  # both surfaces are electrodes
        return row.get("charging", "1") == "1"
    if domain == "free_space":  # tag 50 covers the six faces of the box, which is no single plane
        return inflow != "density_matched"
    return True


def rows():
    """Rows that cover each compatible pair of levels, chosen greedily; the same every time."""
    names = list(FACTORS)
    todo = {frozenset(((a, x), (b, y))) for a, b in itertools.combinations(names, 2)
            for x in FACTORS[a] for y in FACTORS[b] if compatible({a: x, b: y})}
    result = []
    while todo:
        row = dict(min(todo, key=lambda pair: sorted(pair)))
        for name in names:
            if name in row:
                continue
            best = None
            for level in FACTORS[name]:
                trial = dict(row, **{name: level})
                if not compatible(trial):
                    continue
                gain = sum(frozenset(((name, level), item)) in todo for item in row.items())
                if best is None or gain > best[0]:
                    best = gain, level
            row[name] = best[1]
        covered = {frozenset(pair) for pair in itertools.combinations(row.items(), 2)}
        assert covered & todo, row
        todo -= covered
        result.append({name: row[name] for name in names})
    return result


def options(row, directory):
    domain = DOMAIN[row["domain"]]
    surface, top, result = 30, 11, []
    if domain[0] == "sphere":
        case = directory / "case.toml"
        case.write_text(SPHERE.format(periodic=domain[1]))
        result, surface = ["-case", str(case)], 100
    else:
        result = list(domain)
    if row["domain"] == "plasma_box":
        surface = 10
    if row["domain"] == "free_space":
        top = 50
    for name, levels in FACTORS.items():
        if name != "domain":
            result += [text.format(s=surface, t=top) for text in levels[row[name]]]
    return result


class Runner:
    def __init__(self, talus, mpiexec):
        self.talus, self.mpiexec = talus, shlex.split(mpiexec)

    def __call__(self, arguments, output, ranks=1, threads=1, nodes=1):
        launcher = [*self.mpiexec, "-n", str(ranks)] if self.mpiexec else []
        assert launcher or ranks == 1, "more than one rank needs --mpiexec"
        command = [*launcher, str(self.talus), *arguments, "-output", str(output), "-checkpoint_every", str(STOP)]
        environment = dict(os.environ, OMP_NUM_THREADS=str(threads))
        if nodes > 1:
            environment["TALUS_RANKS_PER_NODE"] = str(ranks // nodes)
        done = subprocess.run(command, env=environment, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        (output.parent / (output.name + ".log")).write_text(shlex.join(command) + "\n" + done.stdout)
        if done.returncode:
            lines = [line for line in done.stdout.splitlines() if line.startswith("talus rank")] or done.stdout.splitlines()[-3:]
            raise AssertionError("run failed: " + " / ".join(lines))
        return output


def state(directory, step=STEPS):
    values = {}
    with h5py.File(directory / f"state_{step:08d}.h5", "r") as handle:
        handle.visititems(lambda name, item: values.__setitem__(name, item[()]) if hasattr(item, "shape") else None)
    return values


def same_bits(a, b):
    assert a.keys() == b.keys(), f"datasets differ: {sorted(a.keys() ^ b.keys())}"
    wrong = [name for name in a if a[name].shape != b[name].shape or a[name].tobytes() != b[name].tobytes()]
    detail = []
    for name in wrong:
        x, y = a[name], b[name]
        detail.append(name if x.shape != y.shape or x.dtype.kind != "f" else f"{name} ({np.nanmax(np.abs(x - y)):.2g})")
    assert not wrong, "differ in the last bits: " + ", ".join(detail)


# Which rank holds what, the numbers of the nodes, the image that stands for a periodic node
# (cells/points and cells/vertex have them all), and how often a particle changed ranks.
PARTITION = ("partition/", "cells/field_dof", "surface/node_dof", "nodes/position", "nodes/vertex", "run/events",
             "run/field_iterations", "run/field_diagnostics")
# The nodes are numbered rank by rank; these arrays follow that order.
BY_NODE = ("nodes/", "averages/potential")


def same_physics(a, b, tolerance=1e-10):
    """Equal up to round-off, for another number of threads or ranks; docs/design.md gives its size."""
    assert a.keys() == b.keys(), f"datasets differ: {sorted(a.keys() ^ b.keys())}"
    order = [np.argsort(s["particles/id"]) for s in (a, b)]
    assert np.array_equal(a["particles/id"][order[0]], b["particles/id"][order[1]]), "different particles"
    keep = [0, 1, 3, 4, 5, 6]  # without the migrations
    assert np.array_equal(a["run/events"][keep], b["run/events"][keep]), "different events"
    for name in a:
        if name.startswith(PARTITION) or name == "particles/cell":
            continue
        x, y = a[name], b[name]
        if name.startswith("particles/"):
            x, y = x[order[0]], y[order[1]]
        if name.startswith(BY_NODE):
            x, y = x[a["cells/field_dof"]], y[b["cells/field_dof"]]
        assert x.shape == y.shape, f"{name}: {x.shape} and {y.shape}"
        if x.dtype.kind == "f":
            assert np.allclose(x, y, rtol=tolerance, atol=tolerance, equal_nan=True), \
                f"{name} differs by {np.nanmax(np.abs(x - y)):.2g}"
        else:
            assert np.array_equal(x, y), f"{name} differs"


TIMES = re.compile(r"seconds$")
SOLVER = ("ksp_iterations", "poisson_relative_residual")  # depends on the partition
# Cells move whenever another partition looks better: by the estimated work after every third step, or by the measured
# times after the sixth step, and later when the time lost since then is worth another move.
MOVES = ("-balance_every", "3", "-balance_threshold", "1", "-balance_min_improvement", "0", "-balance_measured")


def moves(directory):
    """During the run; the partition at its start always goes by the estimate."""
    with open(directory / "load_balance.csv", newline="") as handle:
        return sum(line["changed"] == "1" and line["step"] != "0" for line in csv.DictReader(handle))


def same_logs(whole, rest, exact, start=STOP, without=()):
    """Without wall-clock columns. From the line of the step start on, which is compared to round-off: after a restart
    its sums run over the particles in another order."""
    def differ(x, y, step):
        if x == y or (y is not None and not (exact and step > start) and abs(float(x) - float(y)) <= 1e-9 * (1 + abs(float(x)))):
            return False
        return True

    for path in sorted(whole.glob("*.csv")):
        if path.name in ("load_balance.csv", "phases.csv"):
            continue
        tables = []
        for directory in (whole, rest):
            with open(directory / path.name, newline="") as handle:
                tables.append([{k: v for k, v in line.items() if not TIMES.search(k) and k not in without}
                               for line in csv.DictReader(handle) if int(line["step"]) >= start])
        if not tables[0] and not tables[1]:  # a domain without surfaces
            continue
        assert len(tables[0]) == len(tables[1]), f"{path.name}: {len(tables[0])} and {len(tables[1])} lines"
        for x, y in zip(*tables):
            wrong = [f"{k} ({x[k]} and {y.get(k)})" for k in x if differ(x[k], y.get(k), int(x["step"]))]
            assert not wrong, f"{path.name}, step {x['step']}: " + ", ".join(wrong[:6])


def charge_ledger(s):
    ledger = s["run/ledger"]
    charge = np.dot(s["particles/charge"], s["particles/weight"]) + s["cells/surface_load"].sum() + ledger[0] - ledger[2]
    for name in ("run/floating_charge", "nodes/conducted_charge"):
        if name in s:
            charge += s[name].sum()
    scale = np.dot(np.abs(s["particles/charge"]), s["particles/weight"])
    assert abs(charge - s["run/parameters"][4]) < 1e-10 * (1 + scale), "charge is not conserved"


def check_row(row, run, directory, checks, ranks, nodes, measured):
    failures, exact = [], row["domain"] != "triply_periodic"
    same = same_bits if exact else same_physics
    directory.mkdir(parents=True)
    arguments = [*options(row, directory), "-dt", str(DT), "-steps", str(STEPS)]
    whole = state(run(arguments, directory / "whole"))
    charge_ledger(whole)

    def attempt(name, function):
        try:
            function()
        except AssertionError as error:
            failures.append(f"{name}: {error}")

    def restart():
        again = [x for i, x in enumerate(arguments) if x in RESTARTED or (i and arguments[i - 1] in RESTARTED)]
        rest = run(["-restart", str(directory / "whole" / f"state_{STOP:08d}.h5"), "-steps", str(STEPS), *again],
                   directory / "restart")
        same(whole, state(rest))
        same_logs(directory / "whole", rest, exact)

    def scalar():
        other = run([*arguments, "-particle_simd", "false", "-output_every", "2"], directory / "scalar")
        same(whole, state(other))
        same_logs(directory / "whole", other, exact, start=0)

    def divided(name, *extra, **parallel):
        other = run([*arguments, *extra], directory / name, **parallel)
        same_physics(whole, state(other))
        same_logs(directory / "whole", other, False, start=0, without=SOLVER)

    if "restart" in checks:
        attempt("restart", restart)
    if "scalar" in checks:
        attempt("scalar", scalar)
    if "threads" in checks:
        attempt("threads", lambda: divided("threads", threads=2))
    for count in ranks:
        name = f"{count} ranks on {nodes} nodes"
        attempt(name, lambda: divided(f"ranks{count}", *MOVES, "false", ranks=count, nodes=nodes))
        if measured:
            attempt(name + ", by measured times", lambda: divided(f"measured{count}", *MOVES, "true", ranks=count, nodes=nodes))
    return failures


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--talus", type=Path, default=Path("build/talus"))
    parser.add_argument("--mpiexec", default="", help="launcher that takes -n RANKS; empty: start the program directly")
    parser.add_argument("--checks", nargs="*", default=["restart", "scalar", "threads"], choices=["restart", "scalar", "threads"])
    parser.add_argument("--ranks", type=int, nargs="*", default=[], help="numbers of ranks to compare with one; the rows take them in turn")
    parser.add_argument("--jobs", type=int, default=1, help="rows at the same time")
    parser.add_argument("--work", type=Path, default=Path("matrix"))
    parser.add_argument("--only", type=int, nargs="*", help="row numbers")
    parser.add_argument("--list", action="store_true")
    args = parser.parse_args()
    table = rows()
    if args.list:
        for number, row in enumerate(table):
            print(number, " ".join(f"{k}={v}" for k, v in row.items()))
        return 0
    run, work = Runner(args.talus.resolve(), args.mpiexec), args.work.resolve()
    numbers = args.only or range(len(table))
    timed = []  # the moves in each run that goes by measured times

    def check(number):
        directory = work / f"{number:02d}"
        if directory.exists():
            shutil.rmtree(directory)
        try:
            turn, place = divmod(number, max(1, len(args.ranks)))
            ranks, measured = args.ranks[place:place + 1], turn // 2 % 2 == 1
            failures = check_row(table[number], run, directory, args.checks, ranks, 1 + turn % 2, measured)
            if measured and not failures:
                timed.extend(moves(directory / f"measured{count}") for count in ranks)
            return failures
        except AssertionError as error:
            return [str(error)]

    bad = 0
    with ThreadPoolExecutor(args.jobs) as pool:
        for number, failures in zip(numbers, pool.map(check, numbers)):
            bad += bool(failures)
            print("FAIL" if failures else "PASS", number, " ".join(f"{k}={v}" for k, v in table[number].items()), flush=True)
            for text in failures:
                print("    ", text, flush=True)
    still = bool(timed) and not any(timed)
    if timed:
        print(f"{'FAIL ' * still}{sum(timed)} moves by measured times in {len(timed)} runs")
    print(f"{bad} of {len(numbers)} rows failed")
    return bad != 0 or still


if __name__ == "__main__":
    sys.exit(main())
