"""Validate VTK/CSV output and compare physical state across MPI partitions.

Usage: python scripts/compare_outputs.py runs/verify1/io runs/verify4/io
Uses only the Python standard library. Execute on a compute node on KUDPC.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import xml.etree.ElementTree as ET


def array(piece, section, name):
    node = piece.find(f"{section}/DataArray[@Name='{name}']")
    if node is None:
        raise ValueError(f"missing {section}/{name}")
    values = list(map(float, (node.text or "").split()))
    if not all(map(math.isfinite, values)):
        raise ValueError(f"nonfinite {name}")
    return values


def read_state(directory):
    fields = sorted(directory.glob("field_*.pvtu"))
    if not fields:
        raise ValueError(f"no field manifest in {directory}")
    manifest = fields[-1]
    step = manifest.stem.split("_")[1]
    points, cells, surfaces, particles = {}, {}, {}, {}
    pieces = ET.parse(manifest).getroot().findall("PUnstructuredGrid/Piece")
    for source in pieces:
        path = directory / source.attrib["Source"]
        piece = ET.parse(path).getroot().find("UnstructuredGrid/Piece")
        coords = array(piece, "Points", "Points")
        phi = array(piece, "PointData", "phi")
        ids = array(piece, "CellData", "global_cell")
        electric = array(piece, "CellData", "E")
        connectivity = array(piece, "Cells", "connectivity")
        assert len(coords) == 3 * len(phi) == 3 * int(piece.attrib["NumberOfPoints"])
        assert len(electric) == 3 * len(ids) == 3 * int(piece.attrib["NumberOfCells"])
        assert len(connectivity) == 4 * len(ids)
        assert all(0 <= i < len(phi) and int(i) == i for i in connectivity)
        for i, value in enumerate(phi):
            key = tuple(coords[3 * i:3 * i + 3])
            if key in points:
                assert math.isclose(points[key], value, rel_tol=1e-10, abs_tol=1e-12)
            points[key] = value
        for i, cell in enumerate(ids):
            assert int(cell) not in cells
            cells[int(cell)] = electric[3 * i:3 * i + 3]
        particle_file = directory / path.name.replace("field_", "particles_").replace(".vtu", ".csv")
        with particle_file.open() as stream:
            for row in csv.DictReader(stream):
                pid = int(row.pop("id"))
                assert pid not in particles
                values = {k: float(v) for k, v in row.items()}
                assert all(map(math.isfinite, values.values()))
                particles[pid] = values
    sm = directory / f"surface_{step}.pvtp"
    for source in ET.parse(sm).getroot().findall("PPolyData/Piece"):
        piece = ET.parse(directory / source.attrib["Source"]).getroot().find("PolyData/Piece")
        coords = array(piece, "Points", "Points")
        charges = array(piece, "CellData", "charge")
        sigma = array(piece, "CellData", "sigma_mean")
        normal = array(piece, "CellData", "E_normal_plasma")
        assert len(coords) == 9 * len(charges)
        assert len(charges) == len(sigma) == len(normal) == int(piece.attrib["NumberOfPolys"])
        for i, charge in enumerate(charges):
            key = tuple(sorted(tuple(coords[9*i+3*j:9*i+3*j+3]) for j in range(3)))
            assert key not in surfaces
            surfaces[key] = [charge, sigma[i], normal[i]]
    return {"points": points, "cells": cells, "surfaces": surfaces, "particles": particles}


def differences(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys(), "different physical entities or particle IDs"
        return max((differences(a[k], b[k]) for k in a), default=0.0)
    if isinstance(a, list):
        assert len(a) == len(b)
        return max((differences(x, y) for x, y in zip(a, b)), default=0.0)
    assert math.isclose(a, b, rel_tol=1e-8, abs_tol=1e-10), f"rank-dependent value: {a} vs {b}"
    return abs(a - b)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directories", type=Path, nargs="+")
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    reference = read_state(args.directories[0])
    report = {"reference": str(args.directories[0]), "counts": {k: len(v) for k, v in reference.items()}, "comparisons": []}
    for path in args.directories[1:]:
        state = read_state(path)
        errors = {key: differences(reference[key], state[key]) for key in reference}
        report["comparisons"].append({"path": str(path), "maximum_absolute_differences": errors})
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
