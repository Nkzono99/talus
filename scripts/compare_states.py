"""Compare physical HDF5 states across a restart, partition or rank-count change.

Run on a compute node on KUDPC. Requires numpy and h5py. Particle IDs/RNG and
birth counters must match exactly; field/trajectory comparisons allow solver
roundoff. MPI migration counters and rank ownership are intentionally excluded.
"""
import argparse
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import h5py
import numpy as np


def manifest(path):
    root = ET.parse(path.with_suffix(".xdmf")).getroot()
    with h5py.File(path, "r") as handle:
        for item in root.findall(".//DataItem"):
            if ":" not in (item.text or ""):
                continue  # which part of the next item, or its frame
            filename, dataset = item.text.strip().split(":", 1)
            assert filename == path.name
            assert tuple(map(int, item.attrib["Dimensions"].split())) == handle[dataset].shape
        assert handle["run/complete"][()].tolist() == [1]
        assert handle["particles/id"].dtype == np.dtype("<u8")
        assert handle["particles/random_state"].dtype == np.dtype("<u8")
        version = int(handle["run/schema_step_flags"][0])
        if version == 2:
            assert handle["particles/random_state"].shape == (len(handle["particles/id"]), 2)
            assert bytes(handle["configuration/random_algorithm"][()]).decode() == "pcg64-xsl-rr-128-64/streams-v1"
        else:
            assert version == 1
        assert handle["cells/birth_counter"].dtype == np.dtype("<u8")


def compare(reference, candidate, atol, rtol):
    manifest(reference)
    manifest(candidate)
    report = {"reference": str(reference), "candidate": str(candidate), "maximum_errors": {}}
    with h5py.File(reference, "r") as a, h5py.File(candidate, "r") as b:
        ai, bi = (np.argsort(f["particles/id"][()]) for f in (a, b))
        for f, order in ((a, ai), (b, bi)):
            ids = f["particles/id"][()][order]
            assert np.all(ids[1:] > ids[:-1]), "duplicate particle IDs"
        keys = ["cells/id", "cells/vertex", "cells/neighbor", "cells/boundary",
                "cells/node_boundary", "cells/material", "cells/shift", "cells/points",
                "cells/potential", "cells/electric", "cells/surface_load", "cells/birth_counter",
                "run/schema_step_flags", "run/parameters", "run/ledger", "configuration/seed"]
        keys += ["particles/" + name for name in a["particles"]]
        if int(a["run/schema_step_flags"][0]) == 2:
            keys.append("configuration/random_algorithm")
        for key in ("run/conductivity", "run/surface_conductivity", "nodes/conducted_charge", "run/floating_tags", "run/floating_charge", "run/floating_potential",
                    "run/reservoir_schema", "run/reservoir_keys", "run/reservoir_values", "run/reservoir_updates",
                    "run/weight_schema", "run/weight_counts", "run/weight_energy_change"):
            assert (key in a) == (key in b), f"{key}: optional state presence differs"
            if key in a:
                keys.append(key)
        derived = {f: {f"{group}/{name}" for group in ("surface", "averages") if group in f for name in f[group]} for f in (a, b)}
        assert derived[a] == derived[b], f"optional state presence differs: {sorted(derived[a] ^ derived[b])}"
        keys += sorted(derived[a] - {"surface/node_dof"})  # which nodes a rank numbers first depends on the partition
        for key in keys:
            x, y = a[key][()], b[key][()]
            if key == "run/schema_step_flags":
                # Earlier v1 checkpoints predate the optional matrix-free solver flag.
                x = np.append(x, 0) if len(x) == 5 else x
                y = np.append(y, 0) if len(y) == 5 else y
            if key.startswith("particles/"):
                x, y = x[ai], y[bi]
            if key.startswith(("nodes/", "averages/potential")):  # numbered rank by rank
                x, y = x[a["cells/field_dof"][()]], y[b["cells/field_dof"][()]]
            assert x.shape == y.shape, f"{key}: shape {x.shape} != {y.shape}"
            if x.dtype.kind in "iu":
                assert np.array_equal(x, y), f"{key}: discrete state differs"
            else:
                assert np.all(np.isfinite(x)) and np.all(np.isfinite(y)), key
                error = float(np.max(np.abs(x - y), initial=0))
                report["maximum_errors"][key] = error
                assert np.allclose(x, y, atol=atol, rtol=rtol), f"{key}: maximum difference {error}"
        # Migration events depend on the partition; physical events do not.
        keep = [0, 1, 3, 4, 5, 6]
        assert np.array_equal(a["run/events"][()][keep], b["run/events"][()][keep])
        # Older schema-v2 states predate the optional trapped-particle ledger.
        for key, zero in (("run/trapped_events", np.zeros(2, dtype=np.uint64)),
                          ("run/trapped_ledger", np.zeros(1))):
            x = a[key][()] if key in a else zero
            y = b[key][()] if key in b else zero
            assert x.shape == y.shape == zero.shape, key
            if zero.dtype.kind == "u":
                assert np.array_equal(x, y), f"{key}: discrete state differs"
            else:
                assert np.all(np.isfinite(x)) and np.all(np.isfinite(y)), key
                assert np.allclose(x, y, atol=atol, rtol=rtol), key
                report["maximum_errors"][key] = float(np.max(np.abs(x - y), initial=0))
        report["particles"] = len(ai)
        report["charge_defect"] = []
        for f in (a, b):
            ledger = f["run/ledger"][()]
            defect = float(np.dot(f["particles/charge"][()], f["particles/weight"][()])
                           + np.sum(f["cells/surface_load"][()]) + ledger[0] - ledger[2]
                           + sum(np.sum(f[key][()]) for key in ("run/floating_charge", "nodes/conducted_charge") if key in f)
                           - f["run/parameters"][4])
            assert abs(defect) < 1e-10, f"charge defect {defect}"
            report["charge_defect"].append(defect)
    report["passed"] = True
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("candidates", type=Path, nargs="+")
    parser.add_argument("--atol", type=float, default=1e-9)
    parser.add_argument("--rtol", type=float, default=1e-8)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    results = [compare(args.reference, path, args.atol, args.rtol) for path in args.candidates]
    text = json.dumps(results, indent=2)
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
