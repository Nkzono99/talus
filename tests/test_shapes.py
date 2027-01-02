"""Shapes and automatic sizes, from the case file to the mesh. Every solid is compared with its analytic volume."""
import contextlib
import io
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest
import unittest.mock

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / 'tests')]
from mesh_inspector import inspect_mesh
from talus.case import main, mesh, resolve
from talus.meshing import make_geometry, make_terrain

HEAD = '''[normalization]
number_density_cm3 = 5.0
temperature_ev = 10.0
[domain]
box_min_m = [0.0, 0.0, {bottom}]
box_max_m = [16.0, 16.0, {top}]
periodic_axes = [{axes}]
[[particles.species]]
name = "electron"
[[particles.species]]
name = "ion"
distribution.temperature_ev = [10.0, 10.0, 10.0]
distribution.drift_velocity_m_s = [0.0, 0.0, -4.0e5]
[[particles.species]]
name = "photoelectron"
charge_e = -1.0
mass_me = 1.0
'''
SUNLIT = '''[surfaces.ground.emission]
species = "photoelectron"
current_density_a_m2 = 4.5e-6
temperature_ev = 2.2
'''


def part(kind, name, **keys):
    return f'[[mesh.parts]]\nkind = "{kind}"\nname = "{name}"\n' + ''.join(f'{k} = {json.dumps(v)}\n' for k, v in keys.items())


class CaseTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name) / 'case.toml'

    def case(self, *parts, sizes='', axes='"x", "y"', bottom=-10.0, top=10.0, extra=''):
        text = HEAD.format(axes=axes, bottom=bottom, top=top)
        self.path.write_text(text + (f'[mesh]\n{sizes}\n' if sizes else '') + extra + ''.join(parts))
        self.result = resolve(self.path)
        self.unit = self.result['scales']['length']
        return self.result


class ShapeTests(CaseTests):
    def volumes(self, *parts, sizes='surface_size_m = 0.8\nbulk_size_m = 2.5', axes='"x", "y"', **box):
        """{material: volume [m^3]}, {tag: area [m^2]} of the mesh, after the check of every face."""
        self.case(*parts, sizes=sizes, axes=axes, **box)
        volumes, areas, _ = inspect_mesh(mesh(self.path), ('"x"' in axes, '"y"' in axes))
        return {k: v * self.unit**3 for k, v in volumes.items()}, {k: v * self.unit**2 for k, v in areas.items()}

    def test_waisted_pits(self):
        ground, box = part('ground', 'ground'), 16 * 16 * 10
        for waist in (0.6, 1.4):
            volumes, _ = self.volumes(ground, part('cylindrical_pit', 'pit', center_m=[8.0, 8.0], radius_m=3.0, depth_m=6.0, waist=waist))
            hole = math.pi * 6 * 9 * (1 + 2 * waist**2) / 3
            self.assertAlmostEqual(volumes[1] - box, hole, delta=.04 * hole)
            self.assertAlmostEqual(volumes[1] + volumes[2], 2 * box, places=6)
            volumes, _ = self.volumes(ground, part('rectangular_pit', 'pit', center_m=[8.0, 8.0], size_m=[6.0, 4.0], depth_m=6.0, waist=waist))
            self.assertAlmostEqual(volumes[1] - box, 24 * 6 * (1 + waist + waist**2) / 3, places=6)

    def test_ground_profile(self):
        x, z = [0.0, 4.0, 6.0, 10.0, 10.0, 16.0], [0.0, 0.0, 2.0, -1.0, -3.0, 0.0]
        solid = 16 * (160 + sum((a + b) / 2 * (q - p) for p, q, a, b in zip(x, x[1:], z, z[1:])))
        length = sum(math.hypot(q - p, b - a) for p, q, a, b in zip(x, x[1:], z, z[1:]))
        for axis in 'xy':
            volumes, areas = self.volumes(part('ground', 'ground', profile_x_m=x, profile_z_m=z, profile_axis=axis))
            self.assertAlmostEqual(volumes[2], solid, places=6)
            self.assertAlmostEqual(areas[30], 16 * length, places=6)
        with self.assertRaisesRegex(ValueError, 'same height'):
            self.case(part('ground', 'ground', profile_x_m=[0.0, 16.0], profile_z_m=[0.0, 1.0]))
        self.case(part('ground', 'ground', profile_x_m=[0.0, 16.0], profile_z_m=[0.0, 1.0]), axes='"y"')
        for keys, message in ((dict(profile_x_m=[0.0, 9.0], profile_z_m=[0.0, 0.0]), 'one side of the box'),
                              (dict(profile_x_m=[0.0, 9.0, 8.0, 16.0], profile_z_m=[0.0, 1.0, 1.0, 0.0]), 'must not decrease'),
                              (dict(profile_x_m=[0.0, 16.0], profile_z_m=[-10.0, -10.0]), 'inside the box')):
            with self.assertRaisesRegex(ValueError, message):
                self.case(part('ground', 'ground', **keys))

    def test_tube(self):
        for model, tag in (('insulator', 30), ('conductor', 100)):
            volumes, areas = self.volumes(part('tube', 'tube', center_m=[8.0, 8.0, 0.0], radius_m=3.0, inner_radius_m=2.0, height_m=4.0, rotation=[90.0, 0.0, 0.0],
                                               surface_model=model), sizes='surface_size_m = 0.5\nbulk_size_m = 2.5')
            solid, skin = math.pi * 5 * 4, 2 * math.pi * (5 * 4 + 5)
            self.assertAlmostEqual(16 * 16 * 20 - volumes[1], solid, delta=.02 * solid)
            self.assertAlmostEqual(areas[tag], skin, delta=.02 * skin)
        # Without periodic sides, the volume of a hollow conductor comes from its surface.
        self.case(part('tube', 'tube', center_m=[8.0, 8.0, 0.0], radius_m=3.0, inner_radius_m=2.0, height_m=4.0, surface_model='conductor'), axes='',
                  sizes='surface_size_m = 0.5\nbulk_size_m = 2.5')
        self.assertLess(abs(json.loads(mesh(self.path).with_suffix('.mesh.json').read_text())['objects'][0]['relative_volume_error']), .02)
        with self.assertRaisesRegex(ValueError, 'smaller than radius'):
            self.case(part('tube', 'tube', center_m=[8.0, 8.0, 0.0], radius_m=3.0, inner_radius_m=3.0, height_m=4.0))

    def test_plate_spans_the_box(self):
        for axis, axes in (('z', '"x", "y"'), ('x', '"y"')):
            center = [8.0, 8.0, 0.0]
            volumes, areas = self.volumes(part('plate', 'plate', center_m=center, axis=axis, thickness_m=1.0, hole_radius_m=3.0, epsilon_r=3.0), axes=axes)
            face = 16 * (16 if axis == 'z' else 20)
            self.assertAlmostEqual(volumes[3], face - 9 * math.pi, delta=.05 * 9 * math.pi)
            self.assertAlmostEqual(areas[30], 2 * (face - 9 * math.pi) + 6 * math.pi, delta=2)
        volumes, areas = self.volumes(part('plate', 'plate', center_m=center, thickness_m=0.5, surface_model='conductor'))
        self.assertAlmostEqual(volumes[1], 256 * 19.5, places=5)
        self.assertAlmostEqual(areas[100], 512, places=5)

    def test_object_scene_keys(self):
        """boundary_models and the limits reach the mesher of a box that holds only objects."""
        tube = part('tube', 'tube', center_m=[8.0, 8.0, 0.0], radius_m=3.0, inner_radius_m=2.0, height_m=4.0)
        sizes = 'surface_size_m = 0.8\nbulk_size_m = 2.5\n'
        for models, tags in (('top = "open", sides = "open"', {'10', '30', '50'}), ('bottom = "wall"', {'11', '20', '30'})):
            self.case(tube, sizes=sizes + f'boundary_models = {{{models}}}', axes='')
            report = json.loads(mesh(self.path).with_suffix('.mesh.json').read_text())
            self.assertEqual(set(report['mesh']['boundary_triangles']), tags)
        for limit, message in (('max_tets = 100', 'max_tets'), ('min_sicn = 0.99', r'min_sicn=0\.99 near \([-\d., ]+\) m, where the shortest edge is [\d.]+ m')):
            self.case(tube, sizes=sizes + limit, axes='')
            with self.assertRaisesRegex(ValueError, message):
                mesh(self.path)

    def test_crater_leaves_a_step(self):
        """A crater removes nothing outside its opening, in either order of the parts."""
        ground, crater = part('ground', 'ground'), part('crater', 'crater', center_m=[5.0, 8.0], radius_m=3.5, depth_m=1.0)
        step = part('step', 'mesa', center_m=[11.0, 8.0], size_m=[4.0, 4.0], height_m=3.0)
        first, _ = self.volumes(ground, step, crater)
        second, _ = self.volumes(ground, crater, step)
        self.assertAlmostEqual(first[2], second[2], delta=1e-3 * second[2])
        cap = math.pi * (3 * 3.5**2 + 1) / 6
        self.assertAlmostEqual(first[2] - 2560, 48 - cap, delta=.05 * cap)

    def test_joined_body(self):
        bus = dict(surface_model='conductor', body='spacecraft')
        parts = [part('box', 'bus', center_m=[8.0, 8.0, 0.0], size_m=[2.0, 2.0, 2.0], **bus),
                 part('box', 'panel', center_m=[10.5, 8.0, 0.0], size_m=[3.0, 2.0, 0.2], **bus),
                 part('sphere', 'other', center_m=[3.0, 8.0, 0.0], radius_m=1.0, surface_model='conductor')]
        volumes, areas = self.volumes(*parts)
        self.assertEqual({k: self.result['surfaces'][k] for k in ('bus', 'panel', 'spacecraft', 'other')}, dict(bus=100, panel=100, spacecraft=100, other=101))
        self.assertAlmostEqual(areas[100], 24 + 2 * (3 * 2 + 3 * .2), places=5)  # the shared face disappears
        with self.assertRaisesRegex(ValueError, 'same surface_model'):
            self.case(parts[0], parts[1].replace('conductor', 'wall'))
        self.case(parts[0], parts[1].replace('body = "spacecraft"\n', ''))
        with self.assertRaisesRegex(ValueError, 'overlap or touch|builtin'):
            mesh(self.path)

    def lint(self, *parts, **box):
        """The message of `talusx lint`, empty when it passes. `talusx mesh` has to agree."""
        self.case(*parts, **{'sizes': 'surface_size_m = 0.8\nbulk_size_m = 3.0', **box})
        errors = io.StringIO()
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(errors):
            try:
                main(['lint', str(self.path)])
            except SystemExit:
                pass
        if errors.getvalue():
            with self.assertRaises(ValueError):
                mesh(self.path)
        else:
            mesh(self.path)
        return errors.getvalue()

    def test_lint_finds_contacts(self):
        ground = part('ground', 'ground')
        ball = lambda name, x, z, **keys: part('sphere', name, center_m=[x, 8.0, z], radius_m=1.0, **keys)
        stone = lambda **keys: part('boulder', 'stone', center_m=[8.0, 8.0], radius_m=2.0, burial_fraction=0.25, **keys)  # top at z = 3 m
        metal = dict(surface_model='conductor')
        bodies, conductors = 'bodies overlap or touch', 'different floating conductors overlap or touch'
        for first in ((), (ground,)):  # without and with ground: two generators
            box = {} if first else dict(axes='')
            self.assertEqual(self.lint(*first, ball('a', 4.0, 3.0), ball('b', 7.0, 3.0), **box), '')
            for x in (5.0, 6.0):  # crossing, and touching at a point
                self.assertRegex(self.lint(*first, ball('a', 4.0, 3.0), ball('b', x, 3.0), **box), bodies + '|objects (overlap|touch)')
            # The builtin mesher cannot resolve a gap much narrower than its cells: Gmsh takes the scene, and lint stops one that insists.
            self.assertEqual(self.lint(*first, ball('a', 4.0, 3.0), ball('b', 6.1, 3.0), **box), '')
            self.assertEqual(self.result['mesh_mode'], 'gmsh')
            self.assertRegex(self.lint(*first, ball('a', 4.0, 3.0, generator='builtin'), ball('b', 6.1, 3.0), **box), 'reduce surface_size')
            self.assertEqual(self.result['mesh_mode'], 'builtin')
        # A tilted box is clear of the ball although their bounding boxes overlap.
        self.assertEqual(self.lint(ground, part('box', 'bar', center_m=[8.0, 8.0, 5.0], size_m=[8.0, 1.0, 1.0], rotation=[0.0, 45.0, 0.0]), ball('a', 10.0, 7.0)), '')
        for z in (3.5, 4.0, 1.5):  # crossing, touching at a point, inside
            self.assertRegex(self.lint(ground, stone(**metal), ball('a', 8.0, z, **metal)), conductors)
        self.assertRegex(self.lint(part('ground', 'ground', **metal), ball('a', 8.0, 0.5, **metal)), conductors)
        self.assertRegex(self.lint(part('ground', 'ground', **metal), part('box', 'box', center_m=[8.0, 8.0, 1.0], size_m=[2.0, 2.0, 2.0], **metal)), conductors)
        # A conductor may stand on, or in, a dielectric; two dielectrics form a union with the value of the body.
        self.assertEqual(self.lint(ground, stone(), ball('a', 8.0, 3.5, **metal)), '')
        self.assertEqual(self.lint(ground, ball('a', 8.0, 0.0, **metal)), '')
        # Near a pole of the spheres: a shallow overlap, with ground and without, and a point contact.
        for first, x, y, z, radius in (((ground,), 9.0, 8.7, 6.1, 0.5), ((), 9.0, 8.7, 6.1, 0.5), ((), 7.760694600258964, 8.125119020362646, 7.990874359886349, 2.0)):
            pair = [part('sphere', 'a', center_m=[8.0, 8.0, 4.0], radius_m=2.0), part('sphere', 'b', center_m=[x, y, z], radius_m=radius)]
            self.assertRegex(self.lint(*first, *pair, top=12.0, **({} if first else dict(axes=''))), 'overlap or touch')
        # The entities shared after fragmentation are a second, independent check: it has to work without the distances.
        cube = lambda name, x: part('box', name, center_m=[x, 8.0, 5.0], size_m=[2.0, 2.0, 2.0], generator='gmsh')
        for first, module in (((), 'make_geometry'), ((ground,), 'make_terrain')):
            with unittest.mock.patch(f'talus.meshing.{module}.contact', return_value=False) as distance:
                for pair in ((ball('a', 4.0, 5.0), ball('b', 5.0, 5.0)), (cube('a', 4.0), cube('b', 6.0))):  # an overlap, and a common face
                    self.assertRegex(self.lint(*first, *pair, **({} if first else dict(axes=''))), 'overlap|touch')
                self.assertTrue(distance.called)
        # Flat ellipsoids for which the CAD distance is 0 although a gap remains (0.04 and 0.67).
        flat = (part('ellipsoid', 'a', center=[4.298920809053254, 2.4998005833358317, 3.868032389711871], rotation=[33.206474084997836, -53.71945164647351, 90.0],
                     radii=[0.10547477752522287, 2.9749530601248972, 3.4114773723662917])
                + part('cylinder', 'b', center=[0.6448733534041214, 1.5990583196239796, 3.0471074153365856], rotation=[-14.322817982486626, 47.068039188741835, 31.89432250456555],
                       radius=0.0778838141858617, height=2.5826403671529126),
                part('ellipsoid', 'a', center=[8.0, 8.0, 5.0], rotation=[-50.0, 40.0, 70.0], radii=[0.06, 2.8, 0.6])
                + part('ellipsoid', 'b', center=[5.1, 6.7, 3.2], rotation=[40.0, 70.0, -30.0], radii=[0.5, 0.3, 0.3]))
        for pair in flat:
            for axes, module in (('[]', make_geometry), ('["x", "y"]', make_terrain)):
                self.path.write_text(f'[domain]\nbox_min = [-4.0, -4.0, -6.0]\nbox_max = [14.0, 14.0, 12.0]\nperiodic_axes = {axes}\n[mesh]\nmode = "gmsh"\nsurface_size = 0.2\nbulk_size = 3.0\n' + pair)
                module.check_scene(self.path)
        with self.assertRaisesRegex(ValueError, 'need the same surface_model, epsilon_r and conductivities'):
            self.lint(ground, ball('a', 6.0, 5.0, body='s', conductivity=0.1), ball('b', 7.0, 5.0, body='s'))
        # Parts of one body may meet at a point.
        for first in ((), (ground,)):
            self.assertEqual(self.lint(*first, ball('a', 6.0, 5.0, body='s'), ball('b', 8.0, 5.0, body='s'), **({} if first else dict(axes=''))), '')
        # A mesh of its own replaces the one of the parts, which then only name the surfaces.
        self.lint(ground, ball('a', 8.0, 5.0))
        own = mesh(self.path)
        self.assertEqual(self.lint(ground, ball('a', 8.0, 5.0), ball('b', 8.8, 5.0), sizes=f'file = {json.dumps(str(own))}'), '')
        volumes, _ = self.volumes(ground, stone(), ball('a', 8.0, 1.5, epsilon_r=9.0, conductivity=0.1, surface_conductivity=0.2), sizes='surface_size_m = 0.3\nbulk_size_m = 3.0')
        self.assertAlmostEqual(volumes[3], 4 * math.pi / 3, delta=.1 * 4 * math.pi / 3)

    def test_contact_of_convex_solids(self):
        """Contacts made from support functions, without any CAD distance: the point of B farthest along -n on the one of A farthest along n."""
        import gmsh
        from talus.meshing.make_geometry import _object_volumes, contact
        random = np.random.default_rng(3)

        def solid(shape):
            item = dict(shape=shape, scale=[1, 1, 1], position=[0.0, 0.0, 0.0], rotation_deg=list(random.uniform(0, 90, 3)))
            r = np.exp(random.uniform(np.log(.05), np.log(3), 3)) if shape == 'ellipsoid' else random.uniform(.4, 2, 3)  # flat and long ones too
            return {**item, **dict(sphere=dict(radius=r[0]), ellipsoid=dict(radii=list(r)), box=dict(size=list(2 * r)), cylinder=dict(radius=r[0], height=r[1]))[shape]}

        def support(item, n):
            turn = np.eye(3)
            for a, degrees in enumerate(item['rotation_deg']):
                c, s, u, v = math.cos(math.radians(degrees)), math.sin(math.radians(degrees)), (a + 1) % 3, (a + 2) % 3
                step = np.eye(3)
                step[[u, v, u, v], [u, v, v, u]] = c, c, -s, s
                turn = step @ turn
            m = turn.T @ n
            if item['shape'] == 'box':
                return turn @ (np.sign(m) * item['size'] / 2)
            if item['shape'] == 'cylinder':
                return turn @ np.array([*(item['radius'] * m[:2] / np.hypot(*m[:2])), math.copysign(item['height'] / 2, m[2])])
            r = np.array(item.get('radii', [item.get('radius')] * 3))
            return turn @ (r * r * m / np.linalg.norm(r * m))

        shapes = ('sphere', 'ellipsoid', 'box', 'cylinder')
        gmsh.initialize([], readConfigFiles=False)
        self.addCleanup(gmsh.finalize)
        gmsh.option.setNumber('General.Terminal', 0)
        for first in shapes:
            for second in shapes[shapes.index(first):]:
                for _ in range(20):
                    a, b = solid(first), solid(second)
                    n = random.normal(size=3) * [1, 1, 4]
                    n /= np.linalg.norm(n)
                    # Ellipsoids are left to the entities shared after fragmentation; here they must only raise no false alarm.
                    for shift, expected in ((-1e-3, True), (0, True), (1e-3, False), (.05, False), (1, False))['ellipsoid' in (first, second) and 2:]:
                        gmsh.clear()
                        b['position'] = (support(a, n) - support(b, -n) + shift * n).tolist()
                        rows = [(item, _object_volumes(item)[0]) for item in (a, b)]
                        before = gmsh.model.occ.getEntities()
                        self.assertEqual(contact(*rows, 2e-6), expected, (first, second, shift, a, b))
                        self.assertEqual(gmsh.model.occ.getEntities(), before)

    def test_automatic_sizes(self):
        ground, pit = part('ground', 'ground'), part('rectangular_pit', 'pit', center_m=[8.0, 8.0], size_m=[5.0, 5.0], depth_m=8.0)
        sizing = lambda: {k: v * self.unit if isinstance(v, float) else v for k, v in self.result['mesh_sizing'].items()}
        e, me, eps0 = 1.602176634e-19, 9.1093837015e-31, 8.8541878128e-12
        density = 2 * 4.5e-6 / e / math.sqrt(2 * 2.2 * e / (math.pi * me))
        debye = math.sqrt(eps0 * 2.2 / (e * density))
        self.case(ground, pit, extra=SUNLIT)
        self.assertAlmostEqual(sizing()['surface_size'], debye / 4, places=5)
        self.assertEqual({p['name']: p['limited_by'] for p in self.result['mesh_sizing']['parts']}, dict.fromkeys(('ground', 'pit'), 'Debye length of the emitted particles'))
        plain = sizing()
        self.assertAlmostEqual((plain['bulk_size'] - plain['surface_size']) / plain['distance_max'], .2)
        self.case(ground, pit, extra=SUNLIT, sizes='refine = 2.0')
        self.assertAlmostEqual(sizing()['surface_size'], debye / 8, places=5)
        self.assertAlmostEqual(sizing()['distance_max'], plain['distance_max'], places=6)
        self.assertGreater(self.result['mesh_sizing']['estimated_tetrahedra'], 6 * self.case(ground, pit, extra=SUNLIT)['mesh_sizing']['estimated_tetrahedra'])
        # Written sizes stay as they are, and nothing else is filled in.
        self.case(ground, pit, extra=SUNLIT, sizes='surface_size_m = 1.0\nmode = "gmsh"')
        self.assertNotIn('mesh_sizing', self.result)
        self.assertNotIn('bulk_size', self.result['scene']['mesh'])
        self.case(ground, pit, extra=SUNLIT, sizes='surface_size_m = 0.7\nsizing = "auto"\nmode = "gmsh"')
        self.assertAlmostEqual(sizing()['surface_size'], .7)
        with self.assertRaisesRegex(ValueError, 'refine scales automatic sizes'):
            self.case(ground, sizes='surface_size_m = 1.0\nrefine = 2.0')
        with self.assertRaisesRegex(ValueError, 'exceed mesh.max_tets'):
            self.case(ground, extra=SUNLIT, sizes='max_tets = 1000')

    def test_automatic_generator_and_kuhn(self):
        ground = part('ground', 'ground')
        self.case(ground, part('rectangular_pit', 'pit', center_m=[8.0, 8.0], size_m=[4.0, 4.0], depth_m=8.0))
        self.assertEqual(self.result['mesh_mode'], 'kuhn')
        dx = self.result['scene']['mesh']['dx'] * self.unit
        self.assertLessEqual(dx, .4 + 1e-9)
        for length in (16, 6, 10, 8):
            self.assertAlmostEqual(length / dx, round(length / dx), places=6)
        mesh(self.path)
        self.case(ground, part('rectangular_pit', 'pit', center_m=[8.0, 8.0], size_m=[4.0, 4.1234567], depth_m=8.0))
        self.assertEqual(self.result['mesh_mode'], 'gmsh')
        self.assertIn('no Kuhn edge length', self.result['generator_reason'])

    def test_sizes_follow_each_part(self):
        ball = lambda name, x, r: part('sphere', name, center_m=[x, 8.0, 0.0], radius_m=r)
        size = lambda: {p['name']: (p['size'] * self.unit, p['limited_by']) for p in self.result['mesh_sizing']['parts']}
        self.case(ball('small', 3.0, 0.4), ball('large', 9.0, 2.0))
        self.assertAlmostEqual(size()['small'][0], .05)
        self.assertAlmostEqual(size()['large'][0], .25)
        self.case(ball('a', 5.0, 2.0), ball('b', 9.2, 2.0))
        self.assertAlmostEqual(size()['a'][0], .1)
        self.assertEqual(size()['a'][1], 'gap')
        # In one Gmsh mesh, a small pit is fine and the ground away from it is not.
        self.case(part('ground', 'ground'), part('cylindrical_pit', 'pit', center_m=[4.0, 4.0], radius_m=0.5, depth_m=1.0))
        points, h = inspect_mesh(mesh(self.path))[2] * self.unit, size()
        self.assertAlmostEqual(h['pit'][0], .1)
        flat = points[np.abs(points[:, 2]) < 1e-9]
        near = lambda x, y: np.sort(np.linalg.norm(flat[:, :2] - [x, y], axis=1))[4]
        self.assertLess(near(4.5, 4.0), .25)
        self.assertGreater(near(12.0, 12.0), .2)


if __name__ == '__main__':
    unittest.main(verbosity=2)
