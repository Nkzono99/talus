"""Meshes that follow the error of the electric field, and the estimate of that error."""
import json
import math
import unittest

import numpy as np

from test_shapes import CaseTests, part
from talus.case import mesh
from talus.meshing.adapt import Field


class FieldErrorTests(CaseTests):
    def test_mesh_reaches_the_target(self):
        """The mesh is made again until the field error is below the target, and only with automatic sizes and Gmsh."""
        disk = part('cylinder', 'disk', center_m=[8.0, 8.0, 0.0], radius_m=2.0, height_m=0.1, surface_model='conductor', rotation=[0.0, 20.0, 0.0])
        ball = part('sphere', 'ball', center_m=[8.0, 8.0, 0.0], radius_m=2.0)
        def report():
            whole = json.loads(mesh(self.path).with_suffix('.mesh.json').read_text())
            self.assertLess(abs(whole['objects'][0]['relative_volume_error']), .05)
            return whole['mesh']
        self.case(disk, axes='', sizes='field_error = 0.04\nmax_tets = 25000')
        self.assertEqual(self.result['mesh_sizing']['field_error'], .04)
        fine = report()  # about 17,000 tetrahedra: their number is foreseen well enough to stop only what does not fit
        self.assertGreater(fine['passes'][0]['field_error'], .04)
        self.assertLessEqual(fine['field_error'], .04)
        self.assertGreater(len(fine['passes']), 1)
        self.assertGreater(fine['dihedral_min'], 10)
        self.assertLess(fine['dihedral_max'], 165)
        self.case(disk, axes='', sizes='field_error = 0')
        self.assertNotIn('field_error', self.result['mesh_sizing'])
        self.assertNotIn('passes', report())
        self.assertAlmostEqual(self.case(disk, axes='')['mesh_sizing']['field_error'], .02)
        self.assertAlmostEqual(self.case(disk, axes='', sizes='refine = 2.0')['mesh_sizing']['field_error'], .005)
        self.assertNotIn('field_error', self.case(disk, axes='', sizes='sizing = "auto"\nsurface_size_m = 0.5')['mesh_sizing'])
        self.assertEqual(self.case(ball, axes='')['mesh_mode'], 'builtin')
        self.assertEqual(self.case(ball, axes='', sizes='field_error = 0.03')['mesh_mode'], 'gmsh')
        for sizes, message in (('field_error = 0.03\nsurface_size_m = 0.5', 'refines automatic sizes'), ('field_error = 1.0', r'\[0,1\)'),
                               ('field_error = 0.03\nmode = "kuhn"', 'requires mesh.mode auto or gmsh')):
            with self.assertRaisesRegex(ValueError, message):
                self.case(part('ground', 'ground'), sizes=sizes)
        for sizes, message in (('field_error = 0.03\nsizing = "auto"\ndx_m = 0.5', 'does not use mesh.dx'),):
            with self.assertRaisesRegex(ValueError, message):
                self.case(part('ground', 'ground'), sizes=sizes)
        for sizes, made in (('', 'builtin'), ('mode = "kuhn"', 'kuhn')):
            shape = ball if made == 'builtin' else part('ground', 'ground')
            result = self.case(shape, axes='"x", "y"', sizes=sizes)
            self.assertEqual(result['mesh_mode'], made)
            self.assertNotIn('field_error', result['mesh_sizing'])
        # The size grows from the surface of a small part at once: a layer as wide as a share of the box would hold millions of tetrahedra.
        bead = part('sphere', 'bead', center_m=[3.0, 3.0, 3.0], radius_m=0.1, surface_model='conductor')
        self.case(disk, bead, axes='', sizes='field_error = 0.05\nmax_tets = 200000')
        self.assertLess(report()['passes'][0]['tets'], 60000)
        # A written size holds on the later meshes too, also where the error asks for nothing as fine.
        box = part('box', 'box', center_m=[7.0, 7.0, -4.0], size_m=[6.0, 6.0, 6.0], surface_model='conductor', rotation=[0.0, 20.0, 0.0])
        grain = part('sphere', 'grain', center_m=[14.0, 14.0, 6.0], radius_m=0.4, surface_size_m=0.06)
        self.case(box, grain, axes='', sizes='sizing = "auto"\nfield_error = 0.08\ndistance_min_m = 0.1\ndistance_max_m = 3.0')
        both = report()
        self.assertGreater(len(both['passes']), 1)
        self.assertGreater(both['boundary_triangles']['30'], .9 * 4 * math.pi * .4**2 / (math.sqrt(3) / 4 * .06**2))
        self.case(disk, axes='', sizes='field_error = 0.0001\nmax_tets = 60000')
        with self.assertRaisesRegex(ValueError, 'raise mesh.max_tets or mesh.field_error'):
            mesh(self.path)

    def test_error_of_a_charged_sheet(self):
        """A sheet of charge between two plates at 0 V, screened over the length L: phi is a hyperbolic sine, and the error of linear elements is known."""
        n, length = 12, .25
        index = np.arange((n + 1)**3).reshape(n + 1, n + 1, n + 1)
        points = np.stack(np.meshgrid(*[np.linspace(0, 1, n + 1)] * 3, indexing='ij'), -1).reshape(-1, 3)
        corner = np.stack(np.meshgrid(*[np.arange(n)] * 3, indexing='ij'), -1).reshape(-1, 3)
        step = np.eye(3, dtype=int)
        tets = np.concatenate([index[tuple(np.moveaxis(corner[:, None] + np.cumsum([[0, 0, 0], *step[list(order)]], axis=0), -1, 0))]
                               for order in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0))])
        i, j = np.meshgrid(np.arange(n), np.arange(n), indexing='ij')
        def face(k):
            a, b, c, d = index[i, j, k], index[i + 1, j, k], index[i, j + 1, k], index[i + 1, j + 1, k]
            return np.concatenate([np.stack([a, b, d], -1).reshape(-1, 3), np.stack([a, c, d], -1).reshape(-1, 3)])
        triangles = np.concatenate([face(0), face(n), face(n // 2)])
        tags = np.repeat([10, 11, 30], 2 * n * n)
        field = Field(points, tets, np.ones(len(tets), int), triangles, tags, length)
        self.assertAlmostEqual(field.volume.sum(), 1)
        share = field.error({}, np.where(tags == 30, 1., 0.))
        # (h / L)^2 / 12 times the ratio of the integrals of phi^2 / L^2 and of phi'^2 + phi^2 / L^2 over sinh(z / L).
        x = .5 / length
        expected = (1 / (n * length))**2 / 12 * (math.sinh(2 * x) / 2 - x) / math.sinh(2 * x)
        self.assertAlmostEqual(share.sum() / expected, 1, delta=.1)
        # An even share asks for even sizes, and their number for the same error is that of the mesh.
        h, count = field.sizes(field.size**5, float((field.size**5).sum()), .4, [(index[0].ravel(), index[-1].ravel())])
        self.assertLess(np.ptp(h) / h.mean(), 1e-9)
        self.assertAlmostEqual(h.mean() / field.size.mean(), 1)
        self.assertAlmostEqual(count / len(tets), 1)
        # Where one tetrahedron carries nearly all the error, the size falls there, by at most `growth` per length, equally on both periodic faces.
        share[:] = 1e-9; share[0] = 1
        h, _ = field.sizes(share, 1e-3, .4, [(index[0].ravel(), index[-1].ravel())])
        a, b = field.ends.T
        self.assertLess(np.max(np.abs(h[a] - h[b]) - .4 * np.linalg.norm(points[a] - points[b], axis=1)), 1e-3 * h.max())
        np.testing.assert_array_equal(h[index[0]], h[index[-1]])
        self.assertLess(h[0], .5 * h.max())


if __name__ == '__main__':
    unittest.main(verbosity=2)
