"""Terrain geometry contract tests. Run on a compute node on KUDPC."""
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
sys.path.insert(0, str(ROOT / 'scripts'))
from make_terrain import generate, read_scene
# Historical kernel fixtures are internal dictionaries, not a second public schema.
from case_fixture import install_kernel_fixture_reader
install_kernel_fixture_reader("terrain")
from talus.meshing.make_terrain import read_scene


def inspect_mesh(path, periodic=(True, True)):
    """Independent parser/face-incidence check, including omitted periodic faces."""
    with open(path) as f:
        assert f.readline().strip() == '$MeshFormat'
        assert f.readline().strip() == '2.2 0 8'
        assert f.readline().strip() == '$EndMeshFormat'
        assert f.readline().strip() == '$Nodes'
        nodes = {}
        for _ in range(int(f.readline())):
            v, *xyz = f.readline().split()
            nodes[int(v)] = np.array(xyz, float)
        assert f.readline().strip() == '$EndNodes'
        assert f.readline().strip() == '$Elements'
        faces, tagged, volumes, areas, used = defaultdict(list), {}, defaultdict(float), defaultdict(float), set()
        for _ in range(int(f.readline())):
            _, kind, n, *row = map(int, f.readline().split())
            tag, ids = row[0], row[n:]
            if kind == 2:
                key = tuple(sorted(ids))
                assert key not in tagged
                tagged[key] = tag
                a, b, c = [nodes[v] for v in ids]
                areas[tag] += np.linalg.norm(np.cross(b-a, c-a)) / 2
            else:
                assert kind == 4
                used.update(ids)
                p = np.array([nodes[v] for v in ids])
                determinant = np.linalg.det(p[1:] - p[0])
                assert determinant > 0
                volumes[tag] += determinant / 6
                for face in itertools.combinations(ids, 3):
                    faces[tuple(sorted(face))].append(tag)
        assert f.readline().strip() == '$EndElements'
    assert used == set(nodes)
    xyz = np.array(list(nodes.values()))
    lo, hi = xyz.min(axis=0), xyz.max(axis=0)
    unmatched = {}
    for face, mats in faces.items():
        assert len(mats) in (1, 2)
        if len(mats) == 2:
            if (mats[0] == 1) != (mats[1] == 1):
                assert tagged.pop(face) == 30
            else:
                assert face not in tagged
        elif face in tagged:
            tag = tagged.pop(face)
            assert tag in (10, 11, 20, 50) or (tag > 0 and tag not in (1, 2, 30, 40))
        else:
            unmatched[face] = mats[0]
    assert not tagged
    for axis, enabled in enumerate(periodic):
        if not enabled:
            continue
        other = [a for a in range(3) if a != axis]
        low = [v for v, p in nodes.items() if abs(p[axis]-lo[axis]) < 1e-9]
        high = [v for v, p in nodes.items() if abs(p[axis]-hi[axis]) < 1e-9]
        key = lambda v: tuple(np.round(nodes[v][other], 9))
        low_map = {key(v): v for v in low}
        assert len(low_map) == len(low) == len(high)
        mapping = {v: low_map[key(v)] for v in high}
        low_set, high_set = set(low), set(high)
        low_faces = {f: m for f, m in unmatched.items() if set(f) <= low_set}
        high_faces = {f: m for f, m in unmatched.items() if set(f) <= high_set}
        mapped = {tuple(sorted(mapping[v] for v in f)): m for f, m in high_faces.items()}
        assert low_faces == mapped and low_faces
        for face in low_faces.keys() | high_faces.keys():
            unmatched.pop(face)
    assert not unmatched
    return volumes, areas, xyz


BASE = '''[domain]
x = [-2.0, 2.0]
y = [-2.0, 2.0]
z_bottom = -2.0
z_top = 3.0
{domain}
[ground]
{ground}
[mesh]
mode = "{mode}"
surface_size = 0.3
bulk_size = 0.8
{mesh}
{features}
'''
PIT = '''[[features]]
name = "pit"
shape = "rectangular_pit"
center = [0.0, 0.0]
size = [1.0, 1.0]
depth = 1.0
'''


class TerrainTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.config = self.root / 'scene.toml'
        self.output = self.root / 'mesh.msh'

    def scene(self, *, mode='gmsh', features='', domain='', ground='', mesh=''):
        if mode == 'kuhn' and 'dx' not in mesh:
            mesh += '\ndx = 0.5'
        self.config.write_text(BASE.format(**locals()))
        return self.config

    def build(self, **kwargs):
        self.scene(**kwargs)
        report = generate(self.config, self.output, quiet=True, force=True)
        self.assertGreaterEqual(report['min_sicn'], .05)
        disk = json.loads(self.output.with_suffix('.json').read_text())
        self.assertEqual(report['mesh_sha256'], disk['mesh_sha256'])
        return report

    def test_rectangular_pit_both_backends(self):
        for mode in ('gmsh', 'kuhn'):
            with self.subTest(mode=mode):
                r = self.build(mode=mode, features=PIT)
                vol, area, xyz = inspect_mesh(self.output)
                self.assertAlmostEqual(vol[1], 49., places=8)
                self.assertAlmostEqual(vol[2], 31., places=8)
                for tag, expected in ((10, 16.), (11, 16.), (30, 20.)):
                    self.assertAlmostEqual(area[tag], expected, places=8)
                    self.assertAlmostEqual(r['tag_areas'][str(tag)], expected, places=8)
                self.assertEqual(set(area), {10, 11, 30})
                for p in r['probe_points']:
                    self.assertLess(np.linalg.norm(xyz - p, axis=1).min(), 1e-12)
                self.assertIn('pit:wall_midheight', r['probe_labels'])
                self.assertIn('flat_reference', r['probe_labels'])
                self.assertTrue(r['periodic_matching']['x']['node_pairs'] > 0)

    def test_spherical_cap_analytic_volume(self):
        feature = '''[[features]]
shape = "crater"
center = [0.0, 0.0]
radius = 0.8
depth = 0.4
'''
        self.scene(features=feature)
        self.config.write_text(self.config.read_text().replace('surface_size = 0.3', 'surface_size = 0.10'))
        r = generate(self.config, self.output, quiet=True)
        volume, _, _ = inspect_mesh(self.output)
        cap = math.pi * .4 * (3*.8**2 + .4**2) / 6
        self.assertAlmostEqual(r['cad_plasma_volume'] - 48., cap, places=7)
        self.assertLess(abs((volume[1] - 48.) / cap - 1), .05)
        self.assertAlmostEqual(volume[1] + volume[2], 80., places=8)

    def test_cylinder_and_rounded_rims(self):
        for shape, size in (('cylindrical_pit', 'radius = 0.6'), ('rectangular_pit', 'size = [1.2, 1.2]')):
            feature = f'[[features]]\nshape = "{shape}"\ncenter = [0.0,0.0]\n{size}\ndepth = 0.8\n'
            for radius in (0., .1):
                with self.subTest(shape=shape, rim_radius=radius):
                    self.scene(features=feature + f'rim_radius = {radius}\n')
                    self.config.write_text(self.config.read_text().replace('surface_size = 0.3', 'surface_size = 0.12'))
                    r = generate(self.config, self.output, quiet=True, force=True)
                    self.assertGreater(r['plasma_volume'], 48.)
                    if radius == 0:
                        expected = (.6**2 * math.pi if shape == 'cylindrical_pit' else 1.2**2) * .8
                        self.assertAlmostEqual(r['cad_plasma_volume'] - 48., expected, places=7)
                    inspect_mesh(self.output)

    def test_crater_boulder_attachment(self):
        r = generate(ROOT / 'cases/geometry/terrain_crater_boulder.toml', self.output, quiet=True)
        inspect_mesh(self.output)
        self.assertGreater(r['features'][1]['base_z'], 0)
        self.assertEqual(r['scene']['ground']['eps_r'], 4.)

    def test_hole_ground_and_conductor_boulder(self):
        for mode in ('gmsh', 'kuhn'):
            r = self.build(mode=mode, features=PIT, ground='kind="hole"\nboundary_tag=10')
            vol, area, _ = inspect_mesh(self.output)
            self.assertEqual(r['solid_tets'], 0)
            self.assertAlmostEqual(vol[1], 49., places=8)
            self.assertAlmostEqual(area[10], 20., places=8)
        feature = '''[[features]]
shape="boulder"
center=[0.0,0.0]
radius=0.4
burial_fraction=0.25
material="hole"
boundary_tag=10
'''
        r = self.build(features=feature)
        self.assertLess(r['volume']['1'], 48.)
        self.assertLess(r['volume']['2'], 32.)
        self.assertGreater(r['tag_areas']['10'], 16.)
        inspect_mesh(self.output)

    def test_buried_boulder_keeps_its_own_material(self):
        feature = '''[[features]]
shape="boulder"
center=[0.0,0.0]
radius=0.4
burial_fraction=0.25
'''
        plain = self.build(features=feature)
        volume, area, _ = inspect_mesh(self.output)
        own = self.build(features=feature + 'volume_tag=3\n')
        volumes, areas, _ = inspect_mesh(self.output)
        # The whole ball, buried cap included, leaves the ground's material.
        self.assertAlmostEqual(volumes[2] + volumes[3], volume[2], places=6)
        self.assertAlmostEqual(volumes[1], volume[1], places=6)
        self.assertLess(volumes[2], 32.)
        ball = 4 * math.pi * .4**3 / 3
        self.assertTrue(.8 * ball < volumes[3] < ball, volumes[3] / ball)
        self.assertAlmostEqual(areas[30], area[30], places=6)
        self.assertEqual(own['solid_tets'], plain['solid_tets'])

    def test_nonperiodic_open_and_bottom_wall(self):
        for mode in ('gmsh', 'kuhn'):
            r = self.build(mode=mode, domain='periodic=[false,true]\ntop_tag=50', ground='bottom_tag=20')
            _, area, _ = inspect_mesh(self.output, (False, True))
            self.assertEqual(set(area), {20, 30, 50})
            self.assertAlmostEqual(area[20], 56., places=8)
            self.assertEqual(r['solver_options']['inflow_tags'], [])
            self.assertEqual(set(r['periodic_matching']), {'y'})

    def test_floating_hole_tags(self):
        feature = '''[[features]]
shape="boulder"
center=[0.0,0.0]
radius=0.4
burial_fraction=0.25
material="hole"
boundary_tag=123
'''
        result = self.build(features=feature)
        _, areas, _ = inspect_mesh(self.output)
        self.assertGreater(areas[123], 0.)
        self.assertEqual(result['solver_options']['floating_tags'], [123])
        for tag in (0, 1, 2, 11, 30, 40, 50, -12, 12.5, True):
            with self.subTest(tag=tag), self.assertRaises(ValueError):
                self.build(features=feature.replace('boundary_tag=123', f'boundary_tag={str(tag).lower()}'))

    def test_steps_and_trench(self):
        for shape, height in (('step', 'height=0.5'), ('step', 'height=-0.5'), ('trench', 'depth=0.5')):
            feature = f'[[features]]\nshape="{shape}"\ncenter=[0.0,0.0]\nsize=[1.0,2.0]\n{height}\n'
            for mode in ('gmsh', 'kuhn'):
                r = self.build(mode=mode, features=feature)
                inspect_mesh(self.output)
                expected = 47. if height == 'height=0.5' else 49.
                self.assertAlmostEqual(r['plasma_volume'], expected, places=8)

    def test_obj_on_ground(self):
        # Existing closed planar OBJ parser and OCC construction are reused.
        feature = f'''[[features]]
shape="obj"
path="{ROOT / 'cases/geometry/pyramid.obj'}"
center=[0.0,0.0]
scale=0.4
contact_depth=0.02
'''
        r = self.build(features=feature)
        inspect_mesh(self.output)
        self.assertIn('sha256', r['features'][0])

    def test_resting_and_embedded_ellipsoid(self):
        for burial in (0., .4):
            r = self.build(features=f'[[features]]\nshape="boulder"\ncenter=[0.0,0.0]\nradii=[0.4,0.3,0.5]\nburial_fraction={burial}\n')
            inspect_mesh(self.output)
            self.assertGreater(r['features'][0]['effective_burial'], 0)

    def test_units_and_cavity_grid(self):
        r = read_scene(ROOT / 'cases/geometry/terrain_cavity.toml')
        self.assertAlmostEqual(r['mesh']['dx'], .5 / 10.5132)
        self.assertAlmostEqual(r['features'][0]['depth'], 20 / 10.5132)
        self.scene(mode='kuhn', features=PIT)
        self.config.write_text('lambda_D_m=2.0\n' + self.config.read_text())
        r = generate(self.config, self.output, quiet=True)
        self.assertAlmostEqual(r['plasma_volume'], 49/8)
        self.assertIn('probe_points_m', r)
        self.assertAlmostEqual(r['probe_points_m'][0][2], -1.)

    def test_validation_and_output_preservation(self):
        self.build(mode='kuhn', features=PIT)
        before = self.output.read_bytes(), self.output.with_suffix('.json').read_bytes()
        cases = [
            ({'features': PIT + 'bogus=1\n'}, 'unknown keys'),
            ({'features': PIT.replace('depth = 1.0', 'depth = nan')}, 'finite'),
            ({'features': PIT.replace('depth = 1.0', 'depth = 3.0')}, 'leave solid'),
            ({'features': PIT.replace('size = [1.0, 1.0]', 'size = [4.0, 1.0]')}, 'periodic boundary'),
            ({'features': PIT + PIT.replace('"pit"', '"pit2"')}, 'overlapping'),
            ({'domain': 'periodic=[1,true]'}, 'boolean'),
            ({'domain': 'top_tag=10'}, 'top_tag'),
            ({'ground': 'eps_r=0'}, 'positive'),
            ({'mesh': 'min_sicn=2'}, 'min_sicn'),
            ({'mode': 'kuhn', 'features': PIT.replace('size = [1.0, 1.0]', 'size = [1.1, 1.0]')}, 'walls'),
            ({'mode': 'kuhn', 'mesh': 'dx=0.3'}, 'integer multiple'),
            ({'mode': 'kuhn', 'features': PIT + 'rim_radius=0.1'}, 'Kuhn mode'),
        ]
        for kwargs, message in cases:
            with self.subTest(kwargs=kwargs):
                self.scene(**kwargs)
                with self.assertRaisesRegex(ValueError, message):
                    generate(self.config, self.output, quiet=True, force=True)
                self.assertEqual(before, (self.output.read_bytes(), self.output.with_suffix('.json').read_bytes()))
        self.scene()
        with self.assertRaises(FileExistsError):
            generate(self.config, self.output, quiet=True)
        self.scene(mesh='min_sicn=0.999')
        with self.assertRaisesRegex(ValueError, 'SICN'):
            generate(self.config, self.output, quiet=True, force=True)


if __name__ == '__main__':
    unittest.main()
