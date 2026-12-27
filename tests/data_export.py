#!/usr/bin/env python3
"""[export]: what another program of the job receives, against the HDF5 states of the same steps, and the fields that
it gives to the calculation."""
import argparse
import csv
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
# Without a floating conductor, which e0 excludes. The second one has no charge: its field is the external one.
DIELECTRIC = CASE.replace('surface_model = "conductor"\n', "").replace('[fields]\nfloating_surfaces = ["ball"]\n', "")
EMPTY = TINY.replace("ppc = 1", "ppc = 0").replace("steps = 2", "steps = 7").replace("dt = 0.005", "dt = 0.02").replace(
    "every = 2", "every = 1").replace("n = 2", "n = 2\ndielectric = false")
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


MESH = '[[export.connections]]\nfrom = "mesh"\nto = "receiver.mesh"\n'


def given(*names, more=""):
    """The connections for these fields, with the answers of tests/export_receiver.c."""
    return (MESH if "potential" in names else "") + "".join(
        f'[[export.inputs]]\nfrom = "receiver.{name}"\nto = "{name}"\n{more}' for name in names)


def wave(time, position=None):
    """e0 and b0, or the potential, as tests/export_receiver.c gives them for `wave`."""
    swing = np.cos(9 * time)
    if position is not None:
        return .3 * np.sin(2 * np.pi * position[:, 0] - 9 * time) - .5 * swing * position[:, 2]
    return np.array([.3 * swing, -.2, .5 * swing]), np.array([.5, 0, -.4 * swing])


# Cells move after every step that lets another partition look better, however little.
MOVING = ("-balance_every", "1", "-balance_threshold", "1", "-balance_min_improvement", "0", "-balance_measured", "false")


class Received:
    """The frames in a directory that tests/export_receiver.c wrote."""

    def __init__(self, directory):
        self.directory = Path(directory)
        self.log = [json.loads(line) for line in (self.directory / "frames.jsonl").read_text().splitlines()]
        self.frames = [entry for entry in self.log if "port" in entry]
        self.questions = [entry for entry in self.log if "asked" in entry]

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


class Job(unittest.TestCase):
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

    def assert_same_state(self, first, second):
        with h5py.File(self.directory / first) as a, h5py.File(self.directory / second) as b:
            names = []
            b.visititems(lambda name, item: names.append(name) if isinstance(item, h5py.Dataset) else None)
            for name in names:
                if not name.startswith("configuration/"):  # holds the text of the case
                    np.testing.assert_array_equal(a[name][()], b[name][()], name)

    def assert_cells_move(self, output):
        """More than once, not counting the move before the first step."""
        with open(self.directory / output / "load_balance.csv", newline="") as file:
            steps = [int(row["step"]) for row in csv.DictReader(file) if row["changed"] == "1"]
        self.assertGreater(len(set(steps) - {0}), 2, steps)

    def refuse(self, message, processes, *arguments, **options):
        done = self.run_program(processes, *arguments, **options)
        self.assertNotEqual(done.returncode, 0, done.stdout)
        self.assertRegex(done.stdout, message)
        self.assertFalse((self.directory / "no").exists())
        return done.stdout


class DataExportTests(Job):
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
        """Three ranks that hand cells to each other again and again, with two threads."""
        directory = self.write_case(ALL + SELECTED)
        log = self.accept(4, "-case", "case.toml", "-output", "run", *MOVING, threads=2)
        self.assertRegex(log, r"data export: waited \S+ s")
        summary = dict(line.split("=", 1) for line in (self.directory / "run/summary.txt").read_text().splitlines())
        self.assertEqual(summary["ranks"], "3")
        self.assert_cells_move("run")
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

    def test_large_tables_as_messages(self):
        """As if the receiver were on another node. It is slower than the ranks, which wait for each other in memory."""
        directory = self.write_case("""
[[export.connections]]
from = "particles"
to = "receiver.particles"
every = 2
columns = ["x", "y", "z"]
[[export.connections]]
from = "potential"
to = "receiver.potential"
""", case=CASE.replace("ppc = 6", "ppc = 200"))
        self.accept(8, "-case", "case.toml", "-output", "run", "-output_format", "none", "-steps", "20",
                    COTOCOA_TEST_NO_SHARED_MEMORY="1")
        received = Received(directory)
        self.assertEqual(received.steps("particles"), list(range(0, 21, 2)))
        self.assertEqual(received.steps("potential"), list(range(21)))
        self.assertGreater(received.values("particles", 20)["x"].nbytes, 3e6)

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


class InputTests(Job):
    """Fields that the receiver gives. The formulas of a wave are those of the function wave above."""

    def state(self, output, step):
        with h5py.File(self.directory / output / f"state_{step:08d}.h5") as state:
            return {name: state[name][()] for name in (
                "nodes/position", "nodes/potential", "cells/electric", "cells/material", "particles/id", "particles/cell",
                "particles/position", "particles/velocity", "particles/charge", "particles/mass")}

    def assert_close(self, first, second, tolerance):
        """The number of ranks decides the order of nodes and particles."""
        def ordered(state):
            nodes = np.lexsort(np.round(state["nodes/position"], 9).T)
            particles = np.argsort(state["particles/id"])
            return {name: state[name][nodes if name.startswith("nodes/") else particles]
                    for name in ("nodes/position", "nodes/potential", "particles/id", "particles/position", "particles/velocity")}
        first, second = ordered(first), ordered(second)
        for name, values in first.items():
            np.testing.assert_allclose(values, second[name], rtol=0, atol=tolerance, err_msg=name)

    def test_as_in_the_case(self):
        """A steady field from outside does what the same field in the case does."""
        self.write_case("", "magnetic.toml", case=CASE.replace("[fields]\n", "[fields]\nmagnetic = [0.5, 0.0, -0.4]\n"))
        self.write_case(given("b0"), "b0.toml", receiver=" steady")
        self.accept(1, "-case", "magnetic.toml", "-output", "magnetic")
        self.accept(2, "-case", "b0.toml", "-output", "b0")
        self.assert_same_state("b0/state_00000006.h5", "magnetic/state_00000006.h5")
        # -z / 2 has its sources on the electrodes at z = -1/2 and 3/2; the ball floats, the ground is a dielectric.
        self.write_case("", "voltage.toml", case=CASE.replace(
            "[fields]\n", "[fields]\nvoltage_bottom = 0.25\nvoltage_top = -0.75\n"))
        directory = self.write_case(given("potential"), "potential.toml", receiver=" steady")
        self.accept(2, "-case", "voltage.toml", "-output", "voltage")
        self.accept(4, "-case", "potential.toml", "-output", "potential")
        state = self.state("potential", 6)
        self.assert_close(self.state("voltage", 6), state, 1e-7)
        self.assertGreater(np.ptp(state["nodes/potential"]), .9)
        received = Received(directory)
        self.assertEqual([entry.get("port", entry.get("asked")) for entry in received.log], ["mesh"] + ["potential"] * 7)
        self.assertEqual({(entry["units"], entry["axis"], entry["size"]) for entry in received.questions},
                         {("T0/e", "node", len(state["nodes/potential"]))})
        mesh = received.values("mesh", 0)
        np.testing.assert_array_equal(mesh["id"], np.arange(len(mesh["id"])))
        np.testing.assert_array_equal(np.stack([mesh[axis] for axis in "xyz"], axis=1), state["nodes/position"])

    def test_nothing_from_outside(self):
        """Fields of zero leave every bit as it is, and so do connections of which none is an input."""
        self.write_case("", "plain.toml", case=DIELECTRIC)
        self.write_case(given("e0", "b0", "potential"), "zero.toml", receiver=" zero", case=DIELECTRIC)
        self.accept(1, "-case", "plain.toml", "-output", "plain")
        self.accept(2, "-case", "zero.toml", "-output", "zero")
        self.assert_same_state("zero/state_00000006.h5", "plain/state_00000006.h5")

    def test_components(self):
        """A program may give some components of a vector; the others stay at zero. Also on ranks without nodes."""
        self.write_case("", "magnetic.toml", case=DIELECTRIC + "[fields]\nmagnetic = [0.0, 0.0, -0.4]\n")
        directory = self.write_case(given("b0", more="selection = {axis_0 = -1}\n"), "b0.toml", receiver=" steady",
                                    case=DIELECTRIC)
        schema_check(self.directory / "b0.toml")
        self.accept(1, "-case", "magnetic.toml", "-output", "magnetic")
        self.accept(2, "-case", "b0.toml", "-output", "b0")
        self.assert_same_state("b0/state_00000006.h5", "magnetic/state_00000006.h5")
        self.assertEqual({(entry["dimensions"], entry["size"]) for entry in Received(directory).questions}, {(1, 1)})
        self.write_case(given("b0", more="selection = {axis_0 = 2}\n"), "rest.toml", receiver=" steady",
                        case='[run]\nrestart = "b0/state_00000004.h5"\nsteps = 6\n')
        self.accept(2, "-case", "rest.toml", "-output", "rest", "-ksp_rtol", "1e-9")
        self.assert_same_state("rest/state_00000006.h5", "b0/state_00000006.h5")
        directory = self.write_case(given("e0", more="selection = {axis_0 = [0, 1]}\nevery = 3\nahead = 2\n"), "e0.toml",
                                    receiver=" wave", case=EMPTY)
        self.accept(16, "-case", "e0.toml", "-output", "e0")
        self.assertEqual({(entry["dimensions"], entry["size"]) for entry in Received(directory).questions}, {(1, 2)})
        for step in range(8):
            electric = self.state("e0", step)["cells/electric"]
            np.testing.assert_allclose(electric, np.broadcast_to(
                wave(.02 * (step // 3 * 3))[0] * [1, 1, 0], electric.shape), rtol=0, atol=1e-9)

    def test_field_of_each_step(self):
        """Without charge the field of a state is the one that was given for its step, or for the last multiple of
        every; ahead asks earlier."""
        directory = self.write_case(given("potential") + given("e0", more="every = 3\nahead = 2\n") + """
[[export.connections]]
from = "potential"
to = "receiver.seen"
reduce = "max"
""", receiver=" wave", case=EMPTY)
        self.accept(3, "-case", "case.toml", "-output", "run")
        for step in range(8):
            state = self.state("run", step)
            external = wave(.02 * step, state["nodes/position"])
            np.testing.assert_allclose(state["nodes/potential"], external, rtol=0, atol=1e-8)
            with h5py.File(self.directory / f"run/state_{step:08d}.h5") as file:
                points = file["cells/points"][()].reshape(-1, 4, 3)
                values = file["cells/potential"][()].reshape(-1, 4)
            gradient = np.linalg.solve(points[:, 1:] - points[:, :1], (values[:, 1:] - values[:, :1])[..., None])[..., 0]
            np.testing.assert_allclose(state["cells/electric"] + gradient, np.broadcast_to(
                wave(.02 * (step // 3 * 3))[0], gradient.shape), rtol=0, atol=1e-9)
        log = Received(directory).log
        self.assertEqual([entry["step"] for entry in log if entry.get("asked") == "e0"], [0, 3, 6, 9])
        for entry in log:
            if "asked" in entry:
                self.assertAlmostEqual(entry["time"], .02 * entry["step"])
                before = [other["step"] for other in log[:log.index(entry)] if other.get("port") == "seen"]
                asked_at = max(entry["step"] - 2, 0) if entry["asked"] == "e0" else entry["step"]
                self.assertEqual(before, list(range(asked_at)))

    def test_motion_restart_and_ranks(self):
        """The velocities follow from the fields of both ends of a step, with one rank bit by bit after a restart, and
        up to round-off on ranks that hand cells to each other."""
        connections = given("e0", "b0", "potential")
        self.write_case(connections, receiver=" wave", case=DIELECTRIC)
        self.accept(2, "-case", "case.toml", "-output", "run", "-output_every", "1")
        self.accept(4, "-case", "case.toml", "-output", "ranks", *MOVING)
        self.assert_cells_move("ranks")
        rest = self.write_case(connections, "rest.toml", receiver=" wave",
                               case='[run]\nrestart = "run/state_00000003.h5"\nsteps = 6\n[output]\nevery = 6\n')
        self.accept(2, "-case", "rest.toml", "-output", "rest", "-ksp_rtol", "1e-9")
        self.assert_same_state("rest/state_00000006.h5", "run/state_00000006.h5")
        self.assertEqual([entry["step"] for entry in Received(rest).questions[::3]], [3, 4, 5, 6])
        self.assert_close(self.state("run", 6), self.state("ranks", 6), 1e-8)

        def half_kick(state, chosen, step):
            force = (state["particles/charge"] / state["particles/mass"])[chosen, None]
            push = .005 * force * state["cells/electric"][state["particles/cell"][chosen]]
            turn = .005 * force * wave(.02 * step)[1]
            velocity = state["particles/velocity"][chosen] + push
            velocity += np.cross(velocity + np.cross(velocity, turn), 2 * turn / (1 + (turn**2).sum(1, keepdims=True)))
            return velocity + push

        for step in (3, 5):
            before, after = self.state("run", step), self.state("run", step + 1)
            _, first, second = np.intersect1d(before["particles/id"], after["particles/id"], return_indices=True)
            velocity = half_kick(before, first, step)
            moved = np.abs(before["particles/position"][first] + .02 * velocity
                           - after["particles/position"][second]).max(1) < 1e-12  # it met no surface or side
            self.assertGreater(moved.mean(), .5)
            # The second half ends in the velocity of the state: go back from there, as with the opposite charge.
            back = dict(after, **{"particles/charge": -after["particles/charge"]})
            self.assertLess(np.abs(half_kick(back, second[moved], step + 1) - velocity[moved]).max(), 1e-11)

    def test_errors(self):
        self.write_case(given("e0", "potential").replace('to = "e0"', 'to = "e1"'), "name.toml")
        with self.assertRaisesRegex(ValueError, "e1"):
            schema_check(self.directory / "name.toml")
        self.refuse("takes no value e1 .*e0, b0, potential", 2, "-case", "name.toml", "-output", "no")
        self.write_case(given("e0", "b0", "potential"), receiver=" steady")
        schema_check(self.directory / "case.toml")
        for more in ((), ("-check_case",)):
            self.refuse("floating conductors cannot respond to a uniform external field", 1 if more else 3,
                        "-case", "case.toml", "-output", "no", *more)
        self.write_case(given("e0").replace('to = "e0"', 'to = "talus.e0"'), "prefix.toml", receiver=" steady")
        self.refuse("floating conductors cannot respond", 1, "-case", "prefix.toml", "-output", "no", "-check_case")
        self.write_case(given("potential", more="selection = {node = [0, 9]}\n"), "part.toml", receiver=" steady")
        self.refuse("give the potential of every node", 1, "-case", "part.toml", "-output", "no", "-check_case")
        for name, part, message in (("outside", "axis_0 = 3", "the components are 0 .x., 1 .y. and 2 .z., not 3"),
                                    ("range", "axis_0 = [1, 3]", "not 3"), ("axis", "z = 0", "axis_0")):
            self.write_case(given("b0", more=f"selection = {{{part}}}\n"), name + ".toml", receiver=" steady")
            self.refuse(message, 1, "-case", name + ".toml", "-output", "no", "-check_case")
        self.write_case(given("b0"), "broken.toml", receiver=" broken")
        done = self.run_program(3, "-case", "broken.toml", "-output", "run")
        self.assertNotEqual(done.returncode, 0, done.stdout)
        self.assertRegex(done.stdout, "a program gives a nonfinite b0 for step 2")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--talus", type=Path, required=True)
    parser.add_argument("--receiver", type=Path, required=True)
    parser.add_argument("--mpiexec", default="mpiexec")
    args, rest = parser.parse_known_args()
    Job.talus, Job.receiver, Job.mpiexec = args.talus.resolve(), args.receiver.resolve(), shlex.split(args.mpiexec)
    unittest.main(argv=[sys.argv[0], *rest])
