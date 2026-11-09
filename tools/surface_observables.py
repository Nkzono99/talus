#!/usr/bin/env python3
"""Read surface state and tag/species CSV segments as NumPy arrays.

Requires numpy and h5py. This module has no MPI dependency.
"""
from pathlib import Path
import argparse
import csv

import h5py
import numpy as np

EVENTS = ("absorbed", "reflected", "secondary", "photo", "thermal", "escaped", "injected")


def load_surface(path):
    """Return a dict of arrays; event axes are (face, species, event)."""
    with h5py.File(path, "r") as state:
        surface = {name: dataset[...] for name, dataset in state["surface"].items()}
        if "schema" not in surface or surface["schema"][0] != 1:
            raise ValueError("State has no supported surface observable history")
        ns = int(surface["schema"][1])
        nf = len(surface["id"])
        for prefix in ("total", "step"):
            for kind in ("count", "charge"):
                key = f"{prefix}_{kind}"
                surface[key] = surface[key].reshape(nf, ns, len(EVENTS))
        for event in ("absorbed", "emitted"):
            for kind in ("charge", "current_average"):
                key = f"{event}_{kind}"
                surface[key] = surface[key].reshape(nf, ns)
        surface["options"] = state["configuration/surface_options"][...]
        surface["time"] = state["run/parameters"][5]
        surface["net_charge"] = surface["absorbed_charge"] - surface["emitted_charge"]
        surface["net_current_average"] = (
            surface["absorbed_current_average"] - surface["emitted_current_average"]
        )
    return surface


def load_series(*paths):
    """Read CSV segments, sort by (step,tag,species), and merge restart overlap.

    Duplicate rows at the restart step must agree (floating tolerance 1e-12).
    Counts retain uint64 precision. A periodic mesh can have an empty series.
    """
    arrays = []
    for path in paths:
        with Path(path).open(newline="") as stream:
            names = next(csv.reader(stream))
        dtype = [(name, "u8" if "_count" in name else
                  "i8" if name in ("step", "tag", "species", "history_complete") else "f8")
                 for name in names]
        array = np.genfromtxt(path, delimiter=",", names=True, dtype=dtype, ndmin=1)
        arrays.append(array)
    if not arrays:
        raise ValueError("Supply at least one surface.csv")
    if any(array.dtype != arrays[0].dtype for array in arrays):
        raise ValueError("CSV schemas differ")
    combined = np.concatenate(arrays)
    combined.sort(order=("step", "tag", "species"))
    keep = np.ones(len(combined), dtype=bool)
    for i in range(1, len(combined)):
        if all(combined[key][i] == combined[key][i - 1] for key in ("step", "tag", "species")):
            for key in combined.dtype.names:
                a, b = combined[key][i - 1:i + 1]
                equal = np.isclose(a, b, atol=1e-12, rtol=1e-12) if combined[key].dtype.kind == "f" else a == b
                if not equal:
                    raise ValueError(f"Conflicting restart row at step {combined['step'][i]}: {key}")
            keep[i - 1] = False
    return combined[keep]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("state", type=Path)
    parser.add_argument("--csv", nargs="*", type=Path, default=[])
    parser.add_argument("--npz", type=Path, help="Optional NumPy archive destination")
    args = parser.parse_args()
    result = load_surface(args.state)
    if args.csv:
        result["series"] = load_series(*args.csv)
    if args.npz:
        np.savez(args.npz, **result)
    print(f"time={result['time']} faces={len(result['id'])} "
          f"species={result['schema'][1]} window={result['window'].tolist()}")
