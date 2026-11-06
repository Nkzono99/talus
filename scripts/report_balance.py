"""Collect load-balance validation and timing evidence (compute-node payload)."""
import argparse
import csv
import json
import re
from pathlib import Path


def key_values(path):
    return {key: value for key, value in
            (line.split("=", 1) for line in path.read_text().splitlines())}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark", type=Path, default=Path("runs/lb_bench16"))
    parser.add_argument("--verification-prefix", default="runs/lb_verify")
    parser.add_argument("--uneven-verification", type=Path)
    parser.add_argument("--sphere-comparison", type=Path)
    parser.add_argument("--output", type=Path, default=Path("docs/results/load_balance.json"))
    args = parser.parse_args()
    report = {"benchmark": {}, "verification": {}, "state_comparison":
              json.loads((args.benchmark / "state_comparison.json").read_text())}
    for case in ("off", "initial", "dynamic"):
        directory = args.benchmark / case
        with (directory / "load_balance.csv").open() as stream:
            events = list(csv.DictReader(stream))
        with (directory / "diagnostics.csv").open() as stream:
            diagnostics = list(csv.DictReader(stream))
        report["benchmark"][case] = {
            "config": key_values(directory / "run_config.txt"),
            "summary": key_values(directory / "summary.txt"),
            "events": events,
            "max_charge_defect": max(abs(float(row["charge_defect"])) for row in diagnostics),
            "final_diagnostic": diagnostics[-1],
        }
    for ranks in (1, 2, 4):
        directory = Path(f"{args.verification_prefix}{ranks}")
        log = Path("runs/logs") / f"{directory.name}.log"
        text = log.read_text()
        assert "ALL VERIFICATIONS PASSED" in text
        report["verification"][str(ranks)] = {
            "job": re.search(r"Granted job allocation (\d+)", text)[1],
            "repartition": json.loads((directory / "repartition_comparison.json").read_text()),
            "pic": json.loads((directory / "pic_comparison.json").read_text()),
        }
    directory = Path(args.verification_prefix + "_results")
    report["rank_comparison"] = json.loads((directory / "balanced_rank_comparison.json").read_text())
    if args.uneven_verification:
        directory = args.uneven_verification
        report["uneven_verification"] = {
            name: json.loads((directory / f"{name}_comparison.json").read_text())
            for name in ("repartition", "pic")}
    if args.sphere_comparison:
        report["sphere_comparison"] = json.loads(args.sphere_comparison.read_text())
    report["benchmark_jobs"] = re.findall(r"Granted job allocation (\d+)",
        (args.benchmark / "solver.log").read_text() + (args.benchmark / "comparison.log").read_text())
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    for case, data in report["benchmark"].items():
        summary = data["summary"]
        print(case, {key: summary[key] for key in (
            "advance_seconds", "initial_balance_seconds", "balance_seconds", "rebalances",
            "final_work_imbalance", "final_particle_imbalance", "balance_moved_cells", "balance_moved_particles")})
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
