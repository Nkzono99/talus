"""Geometry preprocessing checks; run Python on a compute node on KUDPC."""
from collections import defaultdict
import itertools
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from obj_surface import read_obj
from make_geometry import generate, read_scene
# Historical kernel fixtures are internal dictionaries, not a second public schema.
from case_fixture import install_kernel_fixture_reader
install_kernel_fixture_reader("geometry")
from plasmasim.meshing.make_geometry import read_scene


CUBE = """v -0.5 -0.5 -0.5
v 0.5 -0.5 -0.5
v 0.5 0.5 -0.5
v -0.5 0.5 -0.5
v -0.5 -0.5 0.5
v 0.5 -0.5 0.5
v 0.5 0.5 0.5
v -0.5 0.5 0.5
f 1 4 3 2
f 5 6 7 8
f 1 2 6 5
f 2 3 7 6
f 3 4 8 7
f 4 1 5 8
"""


def mesh_contract(path):
    """Independent MSH parser: face incidence, tags, connectivity and volumes."""
    lines = path.read_text().splitlines()
    assert lines[lines.index("$MeshFormat") + 1] == "2.2 0 8"
    start = lines.index("$Nodes") + 1
    nodes = {int(row[0]): np.array(row[1:], dtype=float)
             for row in (line.split() for line in lines[start + 1:start + 1 + int(lines[start])])}
    start = lines.index("$Elements") + 1
    faces, surfaces, volumes, cells = defaultdict(list), {}, defaultdict(float), []
    used = set()
    for line in lines[start + 1:start + 1 + int(lines[start])]:
        _, kind, ntags, *rest = map(int, line.split())
        material, vertex = rest[0], rest[ntags:]
        if kind == 2:
            assert tuple(sorted(vertex)) not in surfaces
            surfaces[tuple(sorted(vertex))] = material
        elif kind == 4:
            assert material in (1, 2)
            used.update(vertex)
            x = np.array([nodes[v] for v in vertex])
            volume = abs(np.linalg.det(x[1:] - x[0])) / 6
            assert volume > 0
            volumes[material] += volume
            index = len(cells)
            cells.append(material)
            for face in itertools.combinations(vertex, 3):
                faces[tuple(sorted(face))].append(index)
        else:
            raise AssertionError(f"unexpected element type {kind}")
    assert used == set(nodes)
    adjacency = defaultdict(set)
    for face, incident in faces.items():
        assert len(incident) in (1, 2)
        if len(incident) == 1:
            assert surfaces.pop(face) in (10, 11, 20, 50)
        else:
            a, b = incident
            adjacency[a].add(b)
            adjacency[b].add(a)
            if cells[a] != cells[b]:
                assert surfaces.pop(face) == 30
            else:
                assert face not in surfaces
    assert not surfaces
    visited, stack = set(), [0]
    while stack:
        cell = stack.pop()
        if cell not in visited:
            visited.add(cell)
            stack.extend(adjacency[cell] - visited)
    assert len(visited) == len(cells)
    return dict(volumes)


class ObjTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.path = Path(self.temp.name) / "input.obj"

    def read(self, text):
        self.path.write_text(text)
        return read_obj(self.path)

    def test_quads_negative_indices_texture_seams_orientation(self):
        # Mix vertex/texture/normal syntax and inward/outward face ordering.
        text = CUBE.replace("f 5 6 7 8", "f -1/1/1 -2/1/1 -3/1/1 -4/1/1")
        text = text.replace("f 1 4 3 2", "v -0.5 -0.5 -0.5\nf 9//1 4//1 3//1 2//1")
        # The extra seam vertex changes the negative indices above by one.
        text = text.replace("-1/1/1 -2/1/1 -3/1/1 -4/1/1", "-2/1/1 -3/1/1 -4/1/1 -5/1/1")
        surface = self.read(text)
        self.assertEqual(len(surface.vertices), 8)
        self.assertEqual(len(surface.shells), 1)
        self.assertAlmostEqual(surface.volumes[0], 1)

    def test_triangles_and_disconnected_shells(self):
        # Two disjoint tetrahedra in a single OBJ.
        text = "v 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\n"
        text += "v 2 0 0\nv 3 0 0\nv 2 1 0\nv 2 0 1\n"
        for offset in (0, 4):
            for face in ((1, 2, 3), (1, 4, 2), (1, 3, 4), (2, 4, 3)):
                text += "f " + " ".join(str(v + offset) for v in face) + "\n"
        surface = self.read(text)
        self.assertEqual(len(surface.shells), 2)
        np.testing.assert_allclose(surface.volumes, [1/6, 1/6])

    def test_reject_invalid_surfaces(self):
        invalid = [
            (CUBE.rsplit("f", 1)[0], "open or non-manifold"),
            (CUBE + "f 1 4 3 2\n", "duplicate face"),
            (CUBE.replace("f 1 4 3 2", "f 0 4 3 2"), "out of range"),
            (CUBE.replace("f 1 4 3 2", "f 1 4 4 2"), "repeated vertex"),
            (CUBE.replace("v -0.5 -0.5 0.5", "v -0.5 -0.5 0.6"), "nonplanar"),
            (CUBE.replace("v -0.5 -0.5 -0.5", "v nan -0.5 -0.5"), "non-finite"),
            (CUBE.replace("v -0.5 -0.5 -0.5", "v -0.5 -0.5 -0.5 1e-320"), "non-finite"),
            (CUBE + "l 1 2\n", "unsupported OBJ"),
            (CUBE.replace("f 1 4 3 2", "f 1 3 4 2"), "self-crossing"),
        ]
        for text, message in invalid:
            with self.subTest(message=message), self.assertRaisesRegex(ValueError, message):
                self.read(text)


class MeshingTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.directory = Path(self.temp.name)
        self.config = self.directory / "geometry.toml"
        self.output = self.directory / "geometry.msh"
        (self.directory / "cube.obj").write_text(CUBE)

    def mesh(self, text):
        self.config.write_text(text)
        return generate(self.config, self.output, quiet=True)

    def test_transformed_obj_volume_and_conforming_interface(self):
        report = self.mesh('''[domain]
min = [-1.0, -0.5, 0.0]
max = [1.0, 1.5, 2.0]
[mesh]
surface_size = 0.14
bulk_size = 0.4
[[objects]]
shape = "obj"
path = "cube.obj"
scale = [0.3, 0.4, 0.5]
rotation_deg = [20.0, 30.0, 40.0]
position = [0.0, 0.5, 1.0]
''')
        volumes = mesh_contract(self.output)
        self.assertAlmostEqual(volumes[2], .3 * .4 * .5, places=10)
        self.assertAlmostEqual(sum(volumes.values()), 8, places=10)
        self.assertAlmostEqual(report["objects"][0]["cad_volume"], volumes[2], places=10)
        self.assertGreater(report["mesh"]["min_sicn"], 0)
        saved = json.loads(self.output.with_suffix(".mesh.json").read_text())
        self.assertEqual(saved["mesh"]["nodes"], report["mesh"]["nodes"])
        before = self.output.read_bytes()
        with self.assertRaises(FileExistsError):
            generate(self.config, self.output, quiet=True)
        self.config.write_text('[[objects]]\nshape="sphere"\nradius=3\n')
        with self.assertRaisesRegex(ValueError, "strictly inside"):
            generate(self.config, self.output, force=True, quiet=True)
        self.assertEqual(self.output.read_bytes(), before)

    def test_example_all_shapes(self):
        report = generate(ROOT / "cases/geometry/objects.toml", self.output, quiet=True)
        volumes = mesh_contract(self.output)
        self.assertAlmostEqual(sum(volumes.values()), 1, places=10)
        self.assertEqual(len(report["objects"]), 5)
        exact = {"sphere": 4 * math.pi * .12**3 / 3,
                 "ellipsoid": 4 * math.pi * .13 * .08 * .11 / 3,
                 "cylinder": math.pi * .07**2 * .25,
                 "box": .18 * .16 * .2, "obj": .22 * .18 * .22 / 3}
        for obj in report["objects"]:
            tolerance = 0.04 if obj["shape"] in ("sphere", "ellipsoid", "cylinder") else 1e-8
            self.assertLess(abs(obj["mesh_volume"] / exact[obj["shape"]] - 1), tolerance)

    def test_concave_obj_and_multiple_shells(self):
        # L-shaped prism: two concave six-sided caps, six rectangular sides.
        polygon = [(0, 0), (2, 0), (2, 1), (1, 1), (1, 2), (0, 2)]
        text = "".join(f"v {x} {y} {z}\n" for z in (0, 1) for x, y in polygon)
        text += "f 6 5 4 3 2 1\nf 7 8 9 10 11 12\n"
        for i in range(6):
            j = (i + 1) % 6
            text += f"f {i+1} {j+1} {j+7} {i+7}\n"
        # A separate unit tetrahedron, in the same OBJ.
        text += "v 3 0 0\nv 4 0 0\nv 3 1 0\nv 3 0 1\n"
        text += "f 13 14 15\nf 13 16 14\nf 13 15 16\nf 14 16 15\n"
        (self.directory / "concave.obj").write_text(text)
        report = self.mesh('''[mesh]
surface_size = 0.06
bulk_size = 0.18
[[objects]]
shape = "obj"
path = "concave.obj"
scale = 0.15
position = [0.2, 0.3, 0.4]
''')
        self.assertEqual(report["objects"][0]["shells"], 2)
        self.assertAlmostEqual(mesh_contract(self.output)[2], (3 + 1/6) * .15**3, places=10)

    def test_sphere_geometry_converges_with_refinement(self):
        errors = []
        for size in (.1, .035):
            self.output = self.directory / f"sphere_{size}.msh"
            report = self.mesh(f'''[mesh]
surface_size = {size}
bulk_size = 0.2
[[objects]]
shape = "sphere"
radius = 0.2
position = [0.5, 0.5, 0.5]
''')
            errors.append(abs(report["objects"][0]["relative_volume_error"]))
        self.assertLess(errors[1], errors[0] / 3)

    def test_faceted_obj_with_512_triangles(self):
        # Radially perturbed octasphere: a closed irregular mesh, not a CAD box.
        vertices = [np.array(p, dtype=float) for p in
                    ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))]
        faces = [(a, b, c) for a in (0, 1) for b in (2, 3) for c in (4, 5)]
        for _ in range(3):
            midpoints, refined = {}, []
            def midpoint(a, b):
                key = tuple(sorted((a, b)))
                if key not in midpoints:
                    point = vertices[a] + vertices[b]
                    midpoints[key] = len(vertices)
                    vertices.append(point / np.linalg.norm(point))
                return midpoints[key]
            for a, b, c in faces:
                ab, bc, ca = midpoint(a, b), midpoint(b, c), midpoint(c, a)
                refined.extend(((a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)))
            faces = refined
        text = ""
        for x, y, z in vertices:
            radius = .18 * (1 + .15 * math.sin(4 * x) * math.cos(3 * z))
            point = .5 + radius * np.array([x, y, z])
            text += "v " + " ".join(f"{v:.17g}" for v in point) + "\n"
        text += "".join("f " + " ".join(str(v + 1) for v in face) + "\n" for face in faces)
        (self.directory / "irregular.obj").write_text(text)
        report = self.mesh('''[mesh]
surface_size = 0.06
bulk_size = 0.18
[[objects]]
shape = "obj"
path = "irregular.obj"
''')
        self.assertEqual(report["objects"][0]["polygons"], 512)
        self.assertAlmostEqual(mesh_contract(self.output)[2],
                               report["objects"][0]["reference_volume"], places=10)

    def test_nested_shells_rejected(self):
        with self.assertRaisesRegex(ValueError, "overlap|nested"):
            self.mesh('''[[objects]]
shape = "box"
size = [0.6, 0.6, 0.6]
position = [0.5, 0.5, 0.5]
[[objects]]
shape = "sphere"
radius = 0.1
position = [0.5, 0.5, 0.5]
''')

    def test_reject_overlap_touching_outside_and_unknown_keys(self):
        box = '[[objects]]\nshape="box"\nsize=[0.3,0.3,0.3]\nposition=[0.4,0.5,0.5]\n'
        for x, message in ((0.5, "overlap"), (0.7, "touch"), (1.0, "strictly inside")):
            second = f'[[objects]]\nshape="box"\nsize=[0.3,0.3,0.3]\nposition=[{x},0.5,0.5]\n'
            with self.subTest(x=x), self.assertRaisesRegex(ValueError, message):
                self.mesh(box + second)
            self.assertFalse(self.output.exists())
        self.config.write_text(box + 'raduis=0.1\n')
        with self.assertRaisesRegex(ValueError, "unknown keys"):
            read_scene(self.config)
        self.config.write_text(box.replace("size=[0.3,0.3,0.3]", "size=[0.0,0.3,0.3]"))
        with self.assertRaisesRegex(ValueError, "positive"):
            read_scene(self.config)

    def test_open_exterior(self):
        report = self.mesh('''[domain]
boundary = "open"
[mesh]
surface_size = 0.12
bulk_size = 0.25
[[objects]]
shape = "box"
size = [0.2, 0.2, 0.2]
position = [0.5, 0.5, 0.5]
''')
        self.assertEqual(set(report["mesh"]["boundary_triangles"]), {30, 50})
        self.assertAlmostEqual(mesh_contract(self.output)[2], .2**3, places=10)


if __name__ == "__main__":
    unittest.main()
