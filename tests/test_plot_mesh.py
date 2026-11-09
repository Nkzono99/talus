"""Exact-section geometry checks. Run on a compute node on KUDPC."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from plot_mesh import exposed_faces, plane_slice, read_mesh


class MeshSectionTests(unittest.TestCase):
    def test_triangle_has_analytic_area(self):
        points = np.array([[0., 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
        polygons, _, areas = plane_slice(points, np.array([[0, 1, 2, 3]]),
                                        np.array([1]), 0, .5)
        self.assertEqual([len(p) for p in polygons], [3])
        self.assertAlmostEqual(areas.sum(), .125, places=14)
        np.testing.assert_allclose(polygons[0][:, 0], .5)

    def test_quadrilateral_is_not_retriangulated(self):
        points = np.array([[-1., 0, 0], [-1, 1, 0], [1, 0, 0], [1, 0, 1]])
        polygons, _, areas = plane_slice(points, np.array([[0, 1, 2, 3]]),
                                        np.array([2]), 0, 0.)
        self.assertEqual([len(p) for p in polygons], [4])
        self.assertAlmostEqual(areas.sum(), .25, places=14)

    def test_coplanar_shared_face_counted_once(self):
        points = np.array([[0., 0, 0], [0, 1, 0], [0, 0, 1], [-1, 0, 0], [1, 0, 0]])
        cells = np.array([[0, 1, 2, 3], [0, 1, 2, 4]])
        polygons, labels, areas = plane_slice(points, cells, np.array([1, 2]), 0, 0.)
        self.assertEqual(len(polygons), 1)
        self.assertEqual(labels.tolist(), [2])  # Positive-side convention.
        self.assertAlmostEqual(areas.sum(), .5, places=14)
        faces, _ = exposed_faces(cells, np.array([1, 2]))
        self.assertEqual(len(faces), 6)
        self.assertNotIn((0, 1, 2), set(map(tuple, np.sort(faces, axis=1))))

    def test_actual_mesh_slices_cover_unit_square(self):
        path = ROOT / "docs/manuscript/figures/data/mesh_sphere.msh"
        points, cells, materials, triangles, tags = read_mesh(path)
        report = json.loads(path.with_suffix(".mesh.json").read_text())["mesh"]
        self.assertEqual(len(points), report["nodes"])
        self.assertEqual(len(cells), sum(report["tetrahedra"].values()))
        self.assertEqual(int(np.count_nonzero(tags == 30)), report["boundary_triangles"]["30"])
        for axis in range(3):
            for level in (.23, .5, .76):
                with self.subTest(axis=axis, level=level):
                    polygons, _, areas = plane_slice(points, cells, materials, axis, level)
                    self.assertTrue(all(len(p) in (3, 4) for p in polygons))
                    self.assertAlmostEqual(areas.sum(), 1., places=11)


if __name__ == "__main__":
    unittest.main()
