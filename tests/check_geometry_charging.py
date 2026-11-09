"""Check geometry PIC outputs beyond rank equality (compute-node analysis)."""
import csv
import json
from pathlib import Path
import sys

import h5py
import numpy as np


def check(prefix):
    results = []
    for name in ("mixed_1x1", "mixed_2x2", "mixed_4x2", "restart", "mesh_reuse", "obj"):
        directory = prefix / name
        with (directory / "diagnostics.csv").open() as file:
            rows = list(csv.DictReader(file))
        assert rows and int(rows[-1]["step"]) == 12
        defect = max(abs(float(row["charge_defect"])) for row in rows)
        assert defect < 1e-10
        assert all(float(row["poisson_relative_residual"]) < 1e-8 for row in rows)
        with h5py.File(directory / "state_00000012.h5", "r") as state:
            materials = state["cells/material"][()]
            assert set(materials) == {1, 2}
            charges = state["cells/surface_load"][()]
            assert np.isfinite(charges).all() and np.any(charges != 0)
            assert len(state["particles/id"]) > 0
            result = {"case": name, "particles": len(state["particles/id"]),
                      "max_charge_defect": defect, "surface_charge": float(charges.sum()),
                      "passed": True}
        results.append(result)
    (prefix / "charging_checks.json").write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    check(Path(sys.argv[1]))
