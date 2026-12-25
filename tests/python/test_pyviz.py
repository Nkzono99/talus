"""Independent geometric/schema oracles, using unittest and small local fixtures."""
from itertools import permutations
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

import h5py
import numpy as np

import talus
from talus.compare import compare
from talus.sampling import Mesh


def cube():
    nodes = np.array([[x, y, z] for x in (0., 1.) for y in (0., 1.) for z in (0., 1.)])
    tets = []
    for axes in permutations(range(3)):
        vertices, p = [0], np.zeros(3, dtype=int)
        for axis in axes:
            p[axis] = 1
            vertices.append(int(p @ [4, 2, 1]))
        tets.append(vertices)
    return nodes, np.asarray(tets)


def analytic(points):
    return 1 + np.asarray(points) @ [2., -3., .5]


def write_state(path, surface=True, schema=2):
    """Test-owned miniature checkpoint, independent of the package writer/readers."""
    nodes, tets = cube()
    nc, npart = len(tets), 17
    with h5py.File(path, "w") as f:
        f["run/schema_step_flags"] = [schema, 2, 0, 0, 5000, 0]
        f["run/parameters"] = [.1, 1, 0, 1, 0, .2]
        f["run/complete"] = [1]
        f["run/ledger"] = np.zeros(6)
        f["run/events"] = np.arange(7, dtype=np.uint64)
        f["configuration/mesh"] = [8, 8, nc, 0, 0, 0]
        f["configuration/bounds_hmin"] = [0, 0, 0, 1, 1, 1, 1 / np.sqrt(3)]
        f["configuration/seed"] = np.array([42], dtype=np.uint64)
        f["configuration/physics_options"] = np.frombuffer(b"-species_0_name electron\n-species_1_name ion\n", dtype=np.uint8)
        f["configuration/random_algorithm"] = np.frombuffer(b"pcg64-xsl-rr-128-64/streams-v1", dtype=np.uint8)
        f["nodes/vertex"] = np.arange(8, dtype=np.int64)
        f["nodes/position"] = nodes
        f["nodes/potential"] = analytic(nodes)
        f["nodes/boundary"] = np.zeros(8, dtype=np.int32)
        f["cells/id"] = np.array([30, 10, 60, 20, 50, 40], dtype=np.int64)
        f["cells/vertex"] = tets
        f["cells/field_dof"] = tets
        f["cells/points"] = nodes[tets].reshape(-1, 3)
        f["cells/potential"] = analytic(nodes[tets]).ravel()
        f["cells/connectivity"] = np.arange(nc * 4).reshape(nc, 4)
        f["cells/material"] = np.ones(nc, dtype=np.int32)
        f["cells/electric"] = np.tile([-2., 3., -.5], (nc, 1))
        f["cells/neighbor"] = np.tile([-1, -1, -1, 0], (nc, 1))
        f["cells/birth_counter"] = np.arange(nc, dtype=np.uint64)
        f["particles/id"] = np.arange(npart, dtype=np.uint64) + np.uint64(2**63 + 1)
        f["particles/random_state"] = np.arange(npart * 2, dtype=np.uint64).reshape(npart, 2) + np.uint64(2**63)
        f["particles/species"] = np.arange(npart, dtype=np.int32) % 2
        f["particles/cell"] = np.arange(npart, dtype=np.int64) % nc
        f["particles/position"] = np.tile([.2, .3, .4], (npart, 1))
        f["particles/velocity"] = np.arange(npart * 3, dtype=float).reshape(npart, 3)
        f["particles/weight"] = np.arange(1, npart + 1) / 10
        f["particles/charge"] = np.where(np.arange(npart) % 2, 1., -1.)
        f["particles/mass"] = np.ones(npart)
        f["particles/extra_lineage"] = np.arange(npart, dtype=np.uint64)
        if surface:
            rows = [(ci, face) for ci, tet in enumerate(tets) for face in range(4)
                    if np.all(nodes[np.delete(tet, face), 2] == 1)]
            faces = np.array([nodes[np.delete(tets[ci], face)] for ci, face in rows])
            nf = len(faces)
            f["surface/id"] = np.array([4 * ci + face for ci, face in rows], dtype=np.uint64)
            f["surface/cell_id"] = np.array([f["cells/id"][ci] for ci, _ in rows])
            f["surface/points"] = faces.reshape(-1, 3)
            f["surface/connectivity"] = np.arange(nf * 3).reshape(nf, 3)
            f["surface/tag"] = np.full(nf, 12)
            f["surface/area"] = np.full(nf, .5)
            f["surface/sigma"] = np.full(nf, 2.)
            f["surface/charge"] = np.ones(nf)
            f["surface/potential"] = analytic(faces).mean(axis=1)
            f["surface/node_dof"] = np.array([np.delete(tets[ci], face) for ci, face in rows]).ravel()
            f["surface/node_area"] = np.full(nf * 3, 1 / 6)
            f["surface/lit_fraction"] = np.linspace(0, 1, nf)
            f["surface/schema"] = [1, 2, 7, 1]
            f["surface/average_valid"] = [0]
            f["surface/window"] = [0., 0., .2]
            f["surface/absorbed_charge"] = np.zeros((nf, 2))
            f["surface/emitted_charge"] = np.zeros((nf, 2))
            f["surface/normal_electric_flux_average"] = np.zeros(nf)
            f["run/floating_tags"] = [12]
            f["run/floating_charge"] = [2.]
            f["run/floating_potential"] = [.5]


class GeometryTests(unittest.TestCase):
    def setUp(self):
        nodes, tets = cube()
        self.mesh = Mesh(nodes[tets], np.arange(6), tets, np.ones(6, dtype=int))
        self.values = analytic(nodes[tets])

    def test_point_location_and_linear_exactness(self):
        points = np.random.default_rng(17).uniform(0, 1, (100, 3))
        points = np.concatenate((points, self.mesh.points.reshape(-1, 3)))
        np.testing.assert_allclose(self.mesh.sample(self.values, points), analytic(points), atol=2e-15, rtol=0)
        np.testing.assert_allclose(self.mesh.sample(self.values, [.2, .3, .4]), .7, atol=1e-15)
        self.assertTrue(np.isnan(self.mesh.sample(self.values, [-1., 0, 0])))
        with self.assertRaisesRegex(ValueError, "outside"):
            self.mesh.sample(self.values, [-1., 0, 0], outside="raise")

    def test_oblique_plane_and_coplanar_face(self):
        for options in (dict(axis="z", value=.37), dict(axis="z", value=1),
                        dict(origin=[.5, .5, .5], normal=[1, 1, 1])):
            cut = self.mesh.cut(self.values, **options)
            np.testing.assert_allclose(cut.values, analytic(cut.triangles), atol=2e-15, rtol=0)
            np.testing.assert_allclose((cut.triangles - cut.origin) @ cut.normal, 0, atol=3e-16)
        self.assertAlmostEqual(self.mesh.cut(self.values, axis="z", value=1).areas.sum(), 1.)
        diagonal = self.mesh.cut(self.values, origin=[0, 0, 0], normal=[1, -1, 0])
        self.assertAlmostEqual(diagonal.areas.sum(), np.sqrt(2), places=14)
        self.assertEqual(len(self.mesh.cut(self.values, axis="z", value=2).triangles), 0)

    def test_line_and_exact_horizontal_average(self):
        line = self.mesh.line(self.values, [.03, .07, .02], [.97, .88, .99], n=121)
        np.testing.assert_allclose(line.values, analytic(line.points), atol=3e-15, rtol=0)
        h, mean, area = self.mesh.horizontal_average(self.values, [0, .21, .67, 1])
        np.testing.assert_allclose(mean, .5 + .5 * h, atol=2e-15)
        np.testing.assert_allclose(area, 1, atol=2e-15)

    def test_cell_field_and_slab_volumes(self):
        electric = np.tile([-2., 3., -.5], (6, 1))
        value = self.mesh.sample(electric, [[.1, .2, .3], [.8, .7, .6]], location="cell")
        np.testing.assert_array_equal(value, electric[:2])
        np.testing.assert_allclose(self.mesh.volumes, 1 / 6, atol=1e-15)
        np.testing.assert_allclose(self.mesh.slab_volumes([0, .2, .6, 1]), [.2, .4, .4], atol=2e-15)

    def test_periodic_wrap_and_display(self):
        self.mesh.periodic = (True, True, False)
        np.testing.assert_allclose(self.mesh.sample(self.values, [[1.2, -.7, .4]]), [.7], atol=3e-15)
        self.assertEqual(len(list(self.mesh.periodic_shifts(1))), 9)
        self.assertEqual(len(list(self.mesh.periodic_shifts(1, [1, 0, 0]))), 3)
        with self.assertRaises(ValueError):
            list(self.mesh.periodic_shifts(-1))


class CheckpointFixture(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.path = Path(self.temp.name) / "state_00000002.h5"
        write_state(self.path)


class ReaderTests(CheckpointFixture):
    def test_lazy_construction_and_no_implicit_particle_reads(self):
        with patch.object(h5py, "File", side_effect=AssertionError("unexpected file open")):
            state = talus.open(self.path)
        original = h5py.Dataset.__getitem__

        def check(dataset, key):
            if dataset.name.startswith("/particles/"):
                raise AssertionError("implicit particle read")
            return original(dataset, key)

        with patch.object(h5py.Dataset, "__getitem__", check):
            self.assertEqual(state.step, 2)
            self.assertEqual(state.mesh.points.shape, (6, 4, 3))
            self.assertEqual(np.asarray(state.phi).shape, (8,))
            self.assertEqual(state.E.shape, (6, 3))
            self.assertEqual(state.surface.integrated_charge(12), 2)
            self.assertIn("particles/extra_lineage", state.inventory())

    def test_bounded_particle_species_selection(self):
        state = talus.open(self.path)
        sample = state.particles(species="electron", max_particles=3,
                                 fields=("id", "species", "extra_lineage"), chunk_size=4)
        self.assertEqual(sample.population, 9)
        self.assertEqual(sample.nrows, 3)
        np.testing.assert_array_equal(sample["extra_lineage"], [0, 6, 12])
        self.assertEqual(sample["id"].dtype, np.dtype("uint64"))
        self.assertEqual(int(sample["id"][0]), 2**63 + 1)
        chunks = list(state.iter_particles(species=1, stride=2, fields=("extra_lineage",), chunk_size=3))
        np.testing.assert_array_equal(np.concatenate([c["extra_lineage"] for c in chunks]), [1, 5, 9, 13])
        empty = state.particles(species=9, fields=("velocity",))
        self.assertEqual(empty["velocity"].shape, (0, 3))
        with self.assertRaisesRegex(ValueError, "unknown species"):
            state.particles(species="typo")
        with self.assertRaises(ValueError):
            state.particles(stride=0)

    def test_old_optional_groups_and_missing_data(self):
        with h5py.File(self.path, "r+") as f:
            del f["surface"]
            for key in ("floating_tags", "floating_charge", "floating_potential"):
                del f[f"run/{key}"]
            del f["cells/field_dof"]
            f["run/schema_step_flags"][0] = 1
        state = talus.open(self.path)
        self.assertFalse(state.surface.available)
        self.assertEqual(state.floating.nrows, 0)
        self.assertIsNone(state.mesh.field_dof)
        np.testing.assert_allclose(state.phi.at([[.2, .3, .4]]), [.7])
        with self.assertRaisesRegex(talus.MissingDataError, "/surface/sigma"):
            _ = state.surface.sigma

    def test_incomplete_and_unsupported_schema(self):
        with h5py.File(self.path, "r+") as f:
            f["run/complete"][0] = 0
        with self.assertRaisesRegex(talus.SchemaError, "incomplete"):
            _ = talus.open(self.path).step
        with h5py.File(self.path, "r+") as f:
            f["run/complete"][0] = 1
            f["run/schema_step_flags"][0] = 999
        with self.assertRaisesRegex(talus.SchemaError, "unsupported"):
            _ = talus.open(self.path).step

    def test_surface_average_and_named_data(self):
        surface = talus.open(self.path).surface
        self.assertFalse(surface.averages_valid)
        self.assertEqual(surface.absorbed_charge.shape, (2, 2))
        self.assertEqual(surface.node_dof.shape, (2, 3))
        with self.assertRaisesRegex(ValueError, "not valid"):
            surface.plot(quantity="normal_electric_flux_average")

    def test_xdmf_companion(self):
        path = self.path.with_suffix(".xdmf")
        path.write_text(f'<Xdmf><Domain><DataItem Format="HDF" Dimensions="8 3">{self.path.name}:/nodes/position</DataItem></Domain></Xdmf>')
        state = talus.open(path)
        self.assertEqual(state.validate_xdmf(), path)
        path.write_text(path.read_text().replace('Dimensions="8 3"', 'Dimensions="9 3"'))
        with self.assertRaises(talus.SchemaError):
            state.validate_xdmf()

    def test_optional_pyvista(self):
        import importlib.util
        if importlib.util.find_spec("pyvista") is None:
            with self.assertRaisesRegex(ImportError, "optional 'pyvista'"):
                talus.open(self.path).to_pyvista()
        else:
            self.assertEqual(talus.open(self.path).to_pyvista().n_cells, 6)


class ComparisonTests(CheckpointFixture):
    def test_surface_global_ids_above_float_exact_range(self):
        with h5py.File(self.path, "r+") as f:
            f["cells/id"][...] = f["cells/id"][()] + 2**60
            f["surface/cell_id"][...] = f["surface/cell_id"][()] + 2**60
        result = compare(self.path, self.path)
        self.assertTrue(result["passed"], result["differences"])
        self.assertNotIn("surface/id", result["maximum_errors"])

    def test_id_order_and_index_remapping(self):
        candidate = self.path.with_name("reordered.h5")
        shutil.copyfile(self.path, candidate)
        with h5py.File(candidate, "r+") as f:
            cp = np.array([2, 4, 0, 5, 1, 3])
            ci = np.argsort(cp)
            np_ = np.arange(8)[::-1]
            ni = np.argsort(np_)
            for name in f["cells"]:
                a = f[f"cells/{name}"][()]
                if name in ("points", "potential"):
                    a = a.reshape((6, 4) + a.shape[1:])[cp].reshape(a.shape)
                else:
                    a = a[cp]
                if name == "neighbor":
                    a[a >= 0] = ci[a[a >= 0]]
                if name == "field_dof":
                    a = ni[a]
                f[f"cells/{name}"][...] = a
            for name in f["nodes"]:
                f[f"nodes/{name}"][...] = f[f"nodes/{name}"][()][np_]
            for name in f["particles"]:
                a = f[f"particles/{name}"][()][::-1]
                if name == "cell":
                    a = ci[a]
                f[f"particles/{name}"][...] = a
            sid = f["surface/id"][()]
            f["surface/id"][...] = ci[(sid // 4).astype(int)] * 4 + sid % 4
            f["surface/node_dof"][...] = ni[f["surface/node_dof"][()]]
            f["run/events"][2] = 123456
        result = compare(self.path, candidate, atol=0, rtol=0)
        self.assertTrue(result["passed"], result["differences"])

    def test_rng_and_float_mismatch_detected(self):
        candidate = self.path.with_name("changed.h5")
        shutil.copyfile(self.path, candidate)
        with h5py.File(candidate, "r+") as f:
            f["particles/random_state"][0, 0] = np.uint64(2**63 + 1)
        result = compare(self.path, candidate, atol=1, rtol=1)
        self.assertFalse(result["passed"])
        self.assertEqual(result["differences"][0]["dataset"], "particles/random_state")
        with h5py.File(candidate, "r+") as f:
            f["particles/random_state"][0, 0] = np.uint64(2**63)
            f["cells/electric"][0, 0] += .01
        self.assertFalse(compare(self.path, candidate, atol=1e-4, rtol=0)["passed"])
        self.assertTrue(compare(self.path, candidate, atol=.02, rtol=0)["passed"])

    def test_extra_dataset_and_duplicate_id_detected(self):
        candidate = self.path.with_name("changed.h5")
        shutil.copyfile(self.path, candidate)
        with h5py.File(candidate, "r+") as f:
            f["particles/future_field"] = np.zeros(17)
        self.assertFalse(compare(self.path, candidate)["passed"])
        with h5py.File(candidate, "r+") as f:
            f["particles/id"][1] = f["particles/id"][0]
        with self.assertRaisesRegex(talus.SchemaError, "duplicate IDs"):
            compare(self.path, candidate)


class RunAndUnitsTests(unittest.TestCase):
    def test_restart_join_and_large_integer_csv(self):
        with tempfile.TemporaryDirectory() as tmp:
            paths = [Path(tmp) / "first", Path(tmp) / "restart"]
            for i, path in enumerate(paths):
                path.mkdir()
                path.joinpath("run_config.txt").write_text(f"dt=0.1\ninitial_step={2 if i else 0}\n")
                steps = [2, 3] if i else [0, 1, 2, 3, 4]
                path.joinpath("diagnostics.csv").write_text("step,time,particles\n" + "".join(
                    f"{k},{k*.1},{2**63 + k + i}\n" for k in steps))
                for step in steps:
                    path.joinpath(f"state_{step:08d}.h5").touch()
            run = talus.open(paths)
            np.testing.assert_array_equal(run.timeseries["step"], [0, 1, 2, 3])
            self.assertEqual(int(run.timeseries["particles"][2]), 2**63 + 3)
            self.assertEqual(run.states.steps, (0, 1, 2, 3))
            self.assertEqual(run.states[2].path.parent, paths[1])
            self.assertEqual(run.states.at_step(2).path, run.states[2].path)
            self.assertEqual(run.reservoir.nrows, 0)
            # A restart need not write a snapshot at its initial step. The old
            # checkpoint at that boundary still represents the same valid state.
            (paths[1] / "state_00000002.h5").unlink()
            self.assertEqual(talus.open(paths).states.at_step(2).path.parent, paths[0])
            with self.assertRaisesRegex(KeyError, "No saved state"):
                run.states.at_step(9)

    def test_units_roundtrip_and_independent_example(self):
        u = talus.Units(density_m3=5e6, electron_temperature_eV=10)
        for quantity in u.symbols:
            np.testing.assert_allclose(u.from_si(u.to_si([-.3, 0, 1, 2.7], quantity), quantity), [-.3, 0, 1, 2.7])
        # Rounded hand calculations: 10 eV and 5 cm^-3, v=sqrt(e*T/me).
        self.assertAlmostEqual(u.factor("length"), 10.51318159, places=7)
        self.assertAlmostEqual(u.factor("velocity") / 1e6, 1.326205116, places=8)
        self.assertAlmostEqual(u.factor("potential"), 10)
        self.assertAlmostEqual(u.factor("charge"), 1.602176634e-19 * 5e6 * u.factor("length")**3, places=22)
        self.assertAlmostEqual(u.factor("energy"), 10 * u.factor("charge"), places=22)
        self.assertNotEqual(u.factor("charge"), u.factor("species_charge"))
        via_length = talus.Units(lambda_D_m=u.lambda_D_m, electron_temperature_eV=10)
        self.assertAlmostEqual(via_length.density_m3, 5e6, places=6)

    def test_plotted_quantities(self):
        from talus import plot
        from talus.io import Table
        sheath = Table({"electron_barrier": [1.0], "current": [1.0]})
        for name, quantity in (("current", "current_density"), ("sigma_current", None), ("chi_current", None), ("chi_field", None),
                               ("observed_energy", "temperature"), ("electron_flux", "number_flux"), ("potential", "potential")):
            self.assertEqual(plot._quantity(name, sheath), quantity, name)
        for name, quantity in (("current", "current"), ("weight_potential_change", "energy"), ("weight_kinetic_change", "energy"),
                               ("q_plasma", "charge"), ("floating_100_potential", "potential"), ("field_energy", "energy")):
            self.assertEqual(plot._quantity(name, Table({name: [1.0]})), quantity, name)

    def test_surface_shown_without_a_tag(self):
        from types import SimpleNamespace
        from talus import plot

        class Faces(dict):
            available = True

            def select(self, tag):
                return Faces(tag=self["tag"][np.isin(self["tag"], tag)])

        for tags, bodies, shown in (([20, 30, 100], [100], [30]), ([20, 100, 101], [100, 101], [100, 101]), ([10, 20], [], [10, 20])):
            state = SimpleNamespace(surface=Faces(tag=np.array(tags)), floating={"tag": np.array(bodies)})
            self.assertEqual(plot.shown_surface(state)["tag"].tolist(), shown)
            self.assertEqual(plot.shown_surface(state, 20)["tag"].tolist(), [20])

    def test_units_missing_inconsistent_and_terrain(self):
        with self.assertRaises(ValueError):
            talus.Units(density_m3=0)
        with self.assertRaises(ValueError):
            talus.Units(density_m3=5e6, electron_temperature_eV=10, lambda_D_m=1)
        with self.assertRaisesRegex(ValueError, "needs reference"):
            talus.Units(lambda_D_m=2).factor("time")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            (path / "mesh.json").write_text('{"lambda_D_m": 3}')
            (path / "run_config.txt").write_text(f"input_mesh={path / 'mesh.msh'}\n")
            self.assertEqual(talus.open(path).units.to_si(2, "length"), 6)


if __name__ == "__main__":
    unittest.main()
