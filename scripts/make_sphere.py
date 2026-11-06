"""Generate a conforming, locally refined plasma/dielectric sphere mesh using Gmsh.

Run on a compute node on KUDPC. Requires the optional gmsh Python package.
"""
import argparse
from pathlib import Path

import gmsh


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--surface-size", type=float, default=0.05)
    parser.add_argument("--bulk-size", type=float, default=0.14)
    args = parser.parse_args()
    if not 0 < args.surface_size <= args.bulk_size <= 0.5:
        parser.error("require 0 < surface-size <= bulk-size <= 0.5")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    gmsh.initialize()
    try:
        gmsh.model.add("dielectric_sphere")
        occ = gmsh.model.occ
        box = occ.addBox(0, 0, 0, 1, 1, 1)
        sphere = occ.addSphere(0.5, 0.5, 0.5, 0.2)
        _, mapping = occ.fragment([(3, box)], [(3, sphere)])
        occ.synchronize()
        solid = {tag for dim, tag in mapping[1] if dim == 3}
        plasma = {tag for dim, tag in mapping[0] if dim == 3} - solid
        assert solid and plasma
        gmsh.model.addPhysicalGroup(3, sorted(plasma), 1)
        gmsh.model.addPhysicalGroup(3, sorted(solid), 2)
        interface = {
            tag for dim, tag in gmsh.model.getBoundary(
                [(3, tag) for tag in solid], oriented=False
            ) if dim == 2
        }
        outer = {
            tag for dim, tag in gmsh.model.getBoundary(
                [(3, tag) for tag in plasma], oriented=False
            ) if dim == 2
        } - interface
        bottom, top, walls = [], [], []
        for tag in sorted(outer):
            _, _, z = occ.getCenterOfMass(2, tag)
            (bottom if abs(z) < 1e-8 else top if abs(z - 1) < 1e-8 else walls).append(tag)
        for tag, surfaces in [(10, bottom), (11, top), (20, walls), (30, sorted(interface))]:
            assert surfaces
            gmsh.model.addPhysicalGroup(2, surfaces, tag)
        distance = gmsh.model.mesh.field.add("Distance")
        gmsh.model.mesh.field.setNumbers(distance, "SurfacesList", sorted(interface))
        gmsh.model.mesh.field.setNumber(distance, "Sampling", 100)
        threshold = gmsh.model.mesh.field.add("Threshold")
        for key, value in [("InField", distance), ("SizeMin", args.surface_size),
                           ("SizeMax", args.bulk_size), ("DistMin", 0.04), ("DistMax", 0.25)]:
            gmsh.model.mesh.field.setNumber(threshold, key, value)
        gmsh.model.mesh.field.setAsBackgroundMesh(threshold)
        gmsh.option.setNumber("General.NumThreads", 1)
        gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
        gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.option.setNumber("Mesh.Binary", 0)
        gmsh.model.mesh.generate(3)
        gmsh.write(str(args.output))
    finally:
        gmsh.finalize()


if __name__ == "__main__":
    main()
