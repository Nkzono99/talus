#!/usr/bin/env python3
"""[export]: what another program of the job receives, against the HDF5 states of the same steps."""
import argparse
import json
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile
import unittest

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from talus.case import schema_check

CASE = """[run]
dt = 0.02
steps = 6
seed = 7
[domain]
box_min = [0.0, 0.0, -0.5]
box_max = [1.0, 1.0, 1.5]
periodic_axes = ["x", "y"]
[mesh]
surface_size = 0.25
bulk_size = 0.35
[[mesh.parts]]
kind = "ground"
name = "ground"
[[mesh.parts]]
kind = "sphere"
name = "ball"
center = [0.5, 0.5, 0.7]
radius = 0.25
surface_model = "conductor"
[fields]
floating_surfaces = ["ball"]
[particles]
ppc = 6
[surfaces.ground.emission]
species = "electron"
photo_flux = 0.6
photo_temperature = 0.2
sun_direction = [0.3, 0.1, -1.0]
[output]
every = 2
[solver]
ksp_rtol = 1e-9
[[particles.species]]
name = "electron"
[[particles.species]]
name = "ion"
"""
TINY = """[run]
dt = 0.005
steps = 2
[mesh]
[[mesh.parts]]
kind = "slab"
name = "interface"
generator = "auto"
n = 2
[particles]
ppc = 1
[output]
every = 2
[solver]
ksp_rtol = 1e-9
[[particles.species]]
name = "electron"
[[particles.species]]
name = "ion"
"""
TABLES = ("nodes", "cells", "surface", "particles", "potential")  # in the order of sending
ALL = "".join(f'[[export.connections]]\nfrom = "{name}"\nto = "receiver.{name}"\nevery = 2\n'
              for name in reversed(TABLES))
SELECTED = """
[[export.connections]]
from = "potential"
to = "receiver.highest"
reduce = "max"
[[export.connections]]
from = "surface"
to = "receiver.ball"
every = 2
selection = "tag >= 100 and z > 0.7"
columns = ["z", "potential", "id"]
[[export.connections]]
from = "particles"
to = "receiver.ions"
every = 2
selection = {species = 1, z = [0.0, 0.5]}
columns = ["id", "vz"]
[[export.connections]]
from = "particles"
to = "receiver.speeds"
every = 2
columns = ["vx"]
[[export.connections]]
from = "cells"
to = "receiver.shape"
stop = 0
columns = ["id", "node1", "node2", "node3", "node4"]
[[export.connections]]
from = "particles"
to = "receiver.never"
trigger = "max(potential) > 1e9"
"""


class Received:
    """The frames in a directory that tests/export_receiver.c wrote."""

    def __init__(self, directory):
        self.directory = Path(directory)
        self.frames = [json.loads(line) for line in (self.directory / "frames.jsonl").read_text().splitlines()]

    def steps(self, port):
        return [frame["step"] for frame in self.frames if frame["port"] == port]

    def frame(self, port, step):
        return next(frame for frame in self.frames if (frame["port"], frame["step"]) == (port, step))

    def values(self, port, step):
        """An array for a grid; column name -> values for a table, with exact ids."""
        frame = self.frame(port, step)
        values = np.fromfile(self.directory / f"{port}.{step}.bin")
        if not frame["columns"]:
            return values
        table = dict(zip(frame["columns"], values.reshape(frame["rows"], len(frame["columns"])).T))
        if "id" in table:
            table["id"] = np.fromfile(self.directory / f"{port}.{step}.ids", dtype=np.int64)
        return table


def state_tables(path):
    """The columns of each table that the state holds bit by bit, and those compared to round-off: they follow from
    the state, or are sums over the ranks, which add in the order of arrival."""
    with h5py.File(path) as state:
        data = {f"{group}/{name}": state[group][name][()] for group in ("nodes", "cells", "surface", "particles")
                for name in state[group]}
    exact, derived = {}, {}

    def take(table, columns, values):
        for column, value in zip(columns, np.asarray(values).reshape(len(values), -1).T):
            exact[table][column] = value

    def corners(count):
        return [f"{axis}{corner}" for corner in range(1, count + 1) for axis in "xyz"]

    n = len(data["nodes/potential"])
    exact["nodes"] = {"id": np.arange(n), "boundary": data["nodes/boundary"], "potential": data["nodes/potential"]}
    take("nodes", "xyz", data["nodes/position"])
    points = data["cells/points"].reshape(-1, 4, 3)
    exact["cells"] = {name: data["cells/" + name] for name in ("id", "material")}
    take("cells", corners(4), points)
    take("cells", ["node1", "node2", "node3", "node4"], data["cells/field_dof"])
    take("cells", ["potential1", "potential2", "potential3", "potential4"], data["cells/potential"].reshape(-1, 4))
    take("cells", ["ex", "ey", "ez"], data["cells/electric"])
    volume = np.abs(np.linalg.det(points[:, 1:] - points[:, :1])) / 6
    derived["cells"] = dict(zip("xyz", points.mean(1).T), volume=volume,
                            charge_density=data["cells/plasma_load"].reshape(-1, 4).sum(1) / volume)
    points = data["surface/points"].reshape(-1, 3, 3)
    exact["surface"] = {name: data["surface/" + name] for name in (
        "id", "tag", "area", "potential", "normal_electric_raw", "lit_fraction")}
    take("surface", corners(3), points)
    take("surface", ["node1", "node2", "node3"], data["surface/node_dof"].reshape(-1, 3))
    derived["surface"] = dict(zip("xyz", points.mean(1).T))
    derived["surface"].update({name: data["surface/" + name] for name in ("sigma", "charge", "normal_electric_flux")})
    exact["particles"] = {name: data["particles/" + name] for name in ("id", "species", "weight")}
    take("particles", "xyz", data["particles/position"])
    take("particles", ["vx", "vy", "vz"], data["particles/velocity"])
    derived["particles"] = derived["nodes"] = {}
    return exact, derived


class DataExportTests(unittest.TestCase):
    talus = receiver = mpiexec = None

    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.directory = Path(temp.name)

    def write_case(self, connections, name="case.toml", receiver="", case=CASE):
        directory = self.directory / name.replace(".toml", "")
        directory.mkdir()
        command = shlex.join([str(self.receiver), "receiver", str(directory)]) + receiver
        (self.directory / name).write_text(
            f"{case}\n[export.programs.receiver]\ncommand = {json.dumps(command)}\n{connections}" if connections else case)
        return directory

    def run_program(self, processes, *arguments, threads=1, **environment):
        try:
            return subprocess.run([*self.mpiexec, "-n", str(processes), str(self.talus), *map(str, arguments)],
                                  cwd=self.directory, text=True,
                                  env=dict(os.environ, OMP_NUM_THREADS=str(threads), **environment),
                                  timeout=120, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        except subprocess.TimeoutExpired as waited:
            self.fail(f"The job does not end: {arguments}\n{(waited.stdout or b'').decode()}")

    def accept(self, processes, *arguments, **options):
        done = self.run_program(processes, *arguments, **options)
        self.assertEqual(done.returncode, 0, done.stdout)
        return done.stdout

    def compare(self, received, output, steps):
        for step in steps:
            exact, derived = state_tables(self.directory / output / f"state_{step:08d}.h5")
            np.testing.assert_array_equal(received.values("potential", step), exact["nodes"]["potential"])
            for name in exact:
                table = received.values(name, step)
                self.assertEqual(set(table), {*exact[name], *derived[name]}, name)
                for column, expected in exact[name].items():
                    np.testing.assert_array_equal(table[column], expected, f"{name}.{column} at step {step}")
                for column, expected in derived[name].items():
                    np.testing.assert_allclose(table[column], expected, rtol=1e-11, atol=1e-11 * np.abs(expected).max(),
                                               err_msg=f"{name}.{column} at step {step}")

    def test_values_while_cells_move(self):
        """Three ranks that hand cells to each other at every step, with two threads."""
        directory = self.write_case(ALL + SELECTED)
        log = self.accept(4, "-case", "case.toml", "-output", "run", "-balance_every", "1", "-balance_threshold", "1",
                          "-balance_min_improvement", "0", threads=2)
        self.assertRegex(log, r"data export: waited \S+ s")
        summary = dict(line.split("=", 1) for line in (self.directory / "run/summary.txt").read_text().splitlines())
        self.assertEqual(summary["ranks"], "3")
        self.assertGreater(int(summary["balance_moved_cells"]), 0)
        received = Received(directory)
        self.assertEqual([(frame["step"], frame["port"]) for frame in received.frames if frame["port"] in TABLES],
                         [(step, name) for step in (0, 2, 4, 6) for name in TABLES])
        self.compare(received, "run", (0, 2, 4, 6))
        frame = received.frame("potential", 4)
        self.assertEqual((frame["units"], frame["time_unit"], frame["axis"]), ("T0/e", "1/omega_pe", "node"))
        self.assertAlmostEqual(frame["time"], .08)
        self.assertEqual(received.frame("cells", 4)["time_unit"], "1/omega_pe")

        self.assertEqual(received.steps("highest"), list(range(7)))
        self.assertEqual(received.steps("never"), [])
        self.assertEqual(received.steps("shape"), [0])
        first = received.values("cells", 0)
        for column, values in received.values("shape", 0).items():
            np.testing.assert_array_equal(values, first[column])
        for step in (0, 2, 4, 6):
            surface, ball = received.values("surface", step), received.values("ball", step)
            chosen = (surface["tag"] >= 100) & (surface["z"] > .7)
            self.assertTrue(0 < chosen.sum() < len(chosen))
            for column in ("id", "z", "potential"):
                np.testing.assert_array_equal(ball[column], surface[column][chosen])
            particles, ions = received.values("particles", step), received.values("ions", step)
            chosen = (particles["species"] == 1) & (particles["z"] >= 0) & (particles["z"] <= .5)
            self.assertTrue(0 < chosen.sum() < len(chosen))
            for column in ("id", "vz"):
                np.testing.assert_array_equal(ions[column], particles[column][chosen])
            np.testing.assert_array_equal(received.values("speeds", step)["vx"], particles["vx"])
            self.assertEqual(received.values("highest", step), received.values("potential", step).max())

    def test_calculation_is_the_same(self):
        """Every step is sent by a run that writes two states, and written by one that sends nothing."""
        directory = self.write_case(ALL.replace("every = 2", "every = 1"), "export.toml")
        self.write_case("", "plain.toml")
        self.accept(2, "-case", "export.toml", "-output", "export", "-output_every", "6")
        self.accept(1, "-case", "plain.toml", "-output", "plain", "-output_every", "1")
        self.compare(Received(directory), "plain", range(7))
        self.assert_same_state("export/state_00000006.h5", "plain/state_00000006.h5")

    def assert_same_state(self, first, second):
        with h5py.File(self.directory / first) as a, h5py.File(self.directory / second) as b:
            names = []
            b.visititems(lambda name, item: names.append(name) if isinstance(item, h5py.Dataset) else None)
            for name in names:
                if not name.startswith("configuration/"):  # holds the text of the case
                    np.testing.assert_array_equal(a[name][()], b[name][()], name)

    def test_velocities_at_some_steps(self):
        """The closing kick is done early only where a connection takes velocities; particles are split and merged."""
        directory = self.write_case("""
[[export.connections]]
from = "particles"
to = "receiver.places"
columns = ["x", "z"]
[[export.connections]]
from = "particles"
to = "receiver.rising"
every = 2
selection = "vz > 0"
columns = ["id"]
[[export.connections]]
from = "particles"
to = "receiver.latest"
every = 3
delivery = "latest"
sample = 4
columns = ["id", "vx", "weight"]
""", "export.toml")
        self.write_case("", "plain.toml")
        weights = ("-weight_control", "split_merge", "-weight_target_ppc", "4", "-weight_max_ppc", "6", "-weight_every", "3")
        self.accept(2, "-case", "export.toml", "-output", "export", "-output_every", "6", *weights)
        self.accept(1, "-case", "plain.toml", "-output", "plain", "-output_every", "1", *weights)
        received = Received(directory)
        self.assertEqual((received.steps("places"), received.steps("rising")), (list(range(7)), [0, 2, 4, 6]))
        self.assertTrue(received.steps("latest") and set(received.steps("latest")) <= {0, 3, 6})
        expected = {step: state_tables(self.directory / f"plain/state_{step:08d}.h5")[0]["particles"] for step in range(7)}
        for step, particles in expected.items():
            for column, values in received.values("places", step).items():
                np.testing.assert_array_equal(values, particles[column], f"{column} at step {step}")
        for step in received.steps("rising"):
            np.testing.assert_array_equal(received.values("rising", step)["id"], expected[step]["id"][expected[step]["vz"] > 0])
        for step in received.steps("latest"):
            table, particles = received.values("latest", step), expected[step]
            chosen = np.isin(particles["id"], table["id"])
            self.assertTrue(0 < chosen.sum() == len(table["id"]) < len(chosen))
            for column, values in table.items():
                np.testing.assert_array_equal(values, particles[column][chosen], f"{column} at step {step}")
        self.assert_same_state("export/state_00000006.h5", "plain/state_00000006.h5")

    def test_restart(self):
        self.write_case("", "plain.toml")
        self.accept(1, "-case", "plain.toml", "-output", "first", "-steps", "2")
        directory = self.write_case(ALL, "rest.toml", case='[run]\nrestart = "first/state_00000002.h5"\nsteps = 6\n[output]\nevery = 2\n')
        self.accept(3, "-case", "rest.toml", "-output", "rest")
        received = Received(directory)
        self.assertEqual(received.steps("potential"), [4, 6])  # the first run had state 2
        self.compare(received, "rest", (4, 6))

    def refuse(self, message, processes, *arguments, **options):
        done = self.run_program(processes, *arguments, **options)
        self.assertNotEqual(done.returncode, 0, done.stdout)
        self.assertRegex(done.stdout, message)
        self.assertFalse((self.directory / "no").exists())
        return done.stdout

    def test_errors(self):
        self.write_case(ALL.replace('from = "potential"', 'from = "phi"'), "name.toml")
        with self.assertRaisesRegex(ValueError, "phi"):
            schema_check(self.directory / "name.toml")
        self.refuse("phi.*potential", 2, "-case", "name.toml", "-output", "no")
        self.write_case(ALL + 'columns = ["rho"]\n', "column.toml")
        self.refuse("rho", 2, "-case", "column.toml", "-output", "no")
        self.write_case(ALL + "evry = 2\n", "key.toml")
        self.refuse("evry", 2, "-case", "key.toml", "-output", "no")
        self.write_case(ALL + SELECTED)
        schema_check(self.directory / "case.toml")
        self.refuse("none of the 1 ranks", 1, "-case", "case.toml", "-output", "no")
        self.accept(1, "-case", "case.toml", "-check_case")  # these start no program
        self.accept(1, "-case", "case.toml", "-version")
        self.accept(1, "-case", "case.toml", "-mesh_only")
        self.refuse("none of the 1 ranks", 1, "-case", "case.toml", "-check_case", "false", "-output", "no")
        (self.directory / "check.opts").write_text("-check_case\n")  # not seen before the programs have started
        self.assertNotIn("data export", self.accept(2, "-case", "case.toml", "-options_file", "check.opts"))

    def test_ranks_that_own_nothing(self):
        """48 cells and 27 nodes for 15 ranks."""
        directory = self.write_case(ALL, case=TINY)
        self.accept(16, "-case", "case.toml", "-output", "run")
        self.compare(Received(directory), "run", (0, 2))

    def test_errors_after_the_start_end_the_receiver(self):
        """Without them the job would last until its time limit: srun does not end the others by itself."""
        self.write_case(ALL, "broken.toml", case='[run]\nrestart = "broken.h5"\nsteps = 6\n')
        (self.directory / "broken.h5").write_text("no state\n")
        self.refuse("broken.h5", 3, "-case", "broken.toml", "-output", "no")
        self.write_case(ALL)
        self.refuse("PETSC ERROR: .*seven", 3, "-case", "case.toml", "-steps", "seven", "-output", "no")
        log = self.refuse("talus rank 0: Unused options.*-stepz", 3, "-case", "case.toml", "-stepz", "3", "-output", "no")
        self.assertNotIn("before it closed its context", log)

    def test_waiting_time_includes_the_last_frames(self):
        self.write_case('[[export.connections]]\nfrom = "potential"\nto = "receiver.last"\nstart = 6\n', receiver=" slow")
        log = self.accept(2, "-case", "case.toml", "-output", "run", "-output_format", "none")
        self.assertGreater(float(re.search(r"data export: waited (\S+) s", log)[1]), .5)

    def test_programs_that_cotocoa_run_started(self):
        """They wait for talus, also if it only prints something: it has to open the plan, here one that is missing."""
        self.refuse("missing.plan", 1, "-version", COTOCOA_PLAN="missing.plan")

    def test_receiver_that_fails_ends_the_job(self):
        self.write_case(ALL, receiver=" fail")
        done = self.run_program(3, "-case", "case.toml", "-output", "run")
        self.assertNotEqual(done.returncode, 0, done.stdout)
        self.assertRegex(done.stdout, "ended (with exit code 3 )?before it closed its context")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--talus", type=Path, required=True)
    parser.add_argument("--receiver", type=Path, required=True)
    parser.add_argument("--mpiexec", default="mpiexec")
    args, rest = parser.parse_known_args()
    DataExportTests.talus, DataExportTests.receiver = args.talus.resolve(), args.receiver.resolve()
    DataExportTests.mpiexec = shlex.split(args.mpiexec)
    unittest.main(argv=[sys.argv[0], *rest])
