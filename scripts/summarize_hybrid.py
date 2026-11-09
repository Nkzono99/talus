"""Collect small hybrid benchmark summaries; run on a compute node on KUDPC."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np


def collect(directory):
    record = {"directory": str(directory)}
    for line in (directory / "summary.txt").read_text().splitlines():
        key, value = line.split("=", 1)
        record[key] = float(value)
    rows = list(csv.DictReader((directory / "diagnostics.csv").open()))
    record["initial_particles"] = int(rows[0]["particles"])
    record["final_particles"] = int(rows[-1]["particles"])
    record["maximum_charge_defect"] = max(abs(float(row["charge_defect"])) for row in rows)
    record["maximum_poisson_residual"] = max(float(row["poisson_relative_residual"]) for row in rows)
    record["final_kinetic_energy"] = float(rows[-1]["kinetic_energy"])
    record["final_field_energy"] = float(rows[-1]["field_energy"])
    assert record["maximum_charge_defect"] < 1e-10
    assert record["maximum_poisson_residual"] < 1e-8
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix", type=Path)
    parser.add_argument("--json", type=Path, required=True)
    args = parser.parse_args()
    records = [collect(path.parent) for path in sorted(args.prefix.parent.glob(args.prefix.name + "_*/summary.txt"))]
    assert records
    runs = [r for r in records if "_mesh_" not in r["directory"]]
    for record in runs:
        for name in ("initial_particles", "final_particles", "dielectric_hits", "electrode_hits"):
            assert record[name] == runs[0][name], name
        for name in ("final_kinetic_energy", "final_field_energy"):
            assert np.isclose(record[name], runs[0][name], rtol=1e-8, atol=1e-10), name
    args.json.parent.mkdir(parents=True, exist_ok=True)
    args.json.write_text(json.dumps(records, indent=2) + "\n")
    for r in records:
        print(f'{r["directory"]}: advance={r["advance_seconds"]:.3f}s '
              f'mesh={r["mesh_seconds"]:.3f}s '
              f'max_RSS={r["max_rank_peak_rss_bytes"] / 2**20:.1f}MiB '
              f'sum_RSS={r["sum_rank_peak_rss_bytes"] / 2**20:.1f}MiB')


if __name__ == "__main__":
    main()
