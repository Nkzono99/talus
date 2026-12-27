#!/usr/bin/env python3
"""The options of the program itself: what wins over a case file, and what stops a run before it starts."""
import argparse
import csv
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile
import unittest

CASE = """[run]
dt = 0.02
steps = 2
seed = 7
[domain]
periodic_axes = ["x", "y"]
[fields]
voltage_top = 0.5
[output]
every = 1
ema.tau = 0.1
[solver]
ksp_rtol = 1e-9
[[particles.species]]
name = "electron"
"""


class CommandLineTests(unittest.TestCase):
    talus, launcher = "", []

    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.directory = Path(temp.name)
        self.case = self.directory / "case.toml"
        self.case.write_text(CASE)

    def run_program(self, *arguments, ranks=1):
        launcher = [*self.launcher, "-n", str(ranks)] if self.launcher else []
        return subprocess.run([*launcher, self.talus, *map(str, arguments)], cwd=self.directory, text=True,
                              env=dict(os.environ, OMP_NUM_THREADS="1"), stdout=subprocess.PIPE, stderr=subprocess.STDOUT)

    def accept(self, *arguments):
        done = self.run_program(*arguments)
        self.assertEqual(done.returncode, 0, done.stdout)

    def refuse(self, message, *arguments):
        done = self.run_program(*arguments)
        self.assertNotEqual(done.returncode, 0, arguments)
        self.assertRegex(done.stdout, message)

    def last_time(self, output):
        with open(self.directory / output / "diagnostics.csv", newline="") as handle:
            return float(list(csv.DictReader(handle))[-1]["time"])

    def test_precedence_and_restart(self):
        self.accept("-case", self.case, "-output", "whole")
        self.assertAlmostEqual(self.last_time("whole"), .04)
        for name in ("-dt", "-DT"):  # PETSc does not distinguish them
            self.accept("-case", self.case, name, "0.01", "-output", "run" + name)
            self.assertAlmostEqual(self.last_time("run" + name), .02)
            self.refuse("remove override -dt", "-restart", "whole/state_00000002.h5", "-steps", "3", name, "0.5", "-output", "no")
        self.accept("-restart", "whole/state_00000002.h5", "-Steps", "3", "-output", "rest")
        self.assertAlmostEqual(self.last_time("rest"), .06)

    def test_materials_follow_the_common_value(self):
        """A part with a conductivity of its own still takes the permittivity that replaces the one of [fields]."""
        self.case.write_text(CASE.replace("[fields]", """[mesh]
surface_size = 0.25
bulk_size = 0.25
[[mesh.parts]]
kind = "ground"
conductivity = 0.5
[fields]
epsilon_r = 3.0
""").replace("[domain]", "[domain]\nbox_min = [0.0, 0.0, -0.5]\nbox_max = [1.0, 1.0, 0.5]"))
        for name, arguments, epsilon, sheet in (("file", (), "3", "0"), ("line", ("-Epsilon", "12", "-surface_conductivity", "2"), "12", "2"),
                                                ("list", ("-material_epsilon", "5"), "5", "0")):
            self.accept("-case", self.case, *arguments, "-output", name)
            config = dict(line.split("=", 1) for line in (self.directory / name / "run_config.txt").read_text().splitlines() if "=" in line)
            self.assertEqual((config["material_epsilon"], config["dielectric_3_conductivity"], config["dielectric_3_surface_conductivity"]),
                             (epsilon, "0.5", sheet))
            self.assertAlmostEqual(float(config["dielectric_3_charge_relaxation_time"]), float(epsilon) / .5)
        self.refuse("-epsilon needs a number, not abc", "-case", self.case, "-epsilon", "abc")
        self.case.write_text(self.case.read_text().replace("epsilon_r = 3.0", "material_conductivity = [1.0]"))
        self.refuse(r"mesh.parts.<i>.conductivity: conflicts with fields.material_conductivity", "-case", self.case)

    def test_unused_conductivity(self):
        self.case.write_text(CASE.replace("[fields]", "[fields]\nconductivity = 1.0"))
        self.assertNotIn("no dielectric of the mesh", self.run_program("-case", self.case, "-output", "slab").stdout)
        self.assertIn("no dielectric of the mesh", self.run_program("-case", self.case, "-dielectric", "false", "-surface_amplitude", "0",
                                                                    "-output", "vacuum").stdout)
        self.case.write_text(CASE.replace("[fields]", "[normalization]\nnumber_density_cm3 = 5.0\ntemperature_ev = 10.0\n[fields]\n"
                                          "surface_conductivity = 1.0\nsurface_conductivity_siemens = 1.0"))
        self.refuse("surface_conductivity.*conflicts with", "-case", self.case)

    def test_mesh_only(self):
        self.accept("-case", self.case, "-mesh_only", "-write_mesh", "mesh.msh")
        self.assertIn("$Elements", (self.directory / "mesh.msh").read_text())
        for name in ("-steps", "-ema_tau", "-seed", "-species_0_ppc"):
            self.refuse(name + " .ignored", "-mesh_only", "-write_mesh", "other.msh", name, "3")
            self.refuse(name + " .ignored", "-case", self.case, "-mesh_only", "-write_mesh", "other.msh", name, "3")
        self.refuse("-species_0_ppc .ignored", "-mesh_only", "-write_mesh", "other.msh", "-Species_0_ppc", "3")
        self.refuse("Unused options.*-stepz", "-case", self.case, "-mesh_only", "-write_mesh", "other.msh", "-stepz", "3")

    def test_free_space_slab(self):
        self.case.write_text(CASE.replace("[domain]", '[domain]\nboundary = "open"').replace('periodic_axes = ["x", "y"]', "")
                             .replace("voltage_top = 0.5", "free_space = true").replace("ksp_rtol = 1e-9", "") + '[particles.species.inflow]\nsurfaces = ["top"]\n')
        self.accept("-case", self.case, "-output", "vacuum")  # the names must match the tags of the generated mesh
        self.refuse("open only with fields.free_space", "-case", self.case, "-free_space", "false")
        self.case.write_text(self.case.read_text().replace("free_space = true", ""))
        self.accept("-case", self.case, "-free_space", "-output", "vacuum2")

    def test_check_case(self):
        self.accept("-case", self.case, "-check_case")
        self.case.write_text(CASE.replace("[domain]", "[domain]\nbox_max = [2.0, 1.0, 1.0]"))
        for check in ((), ("-check_case",)):
            self.refuse("unit cube", "-case", self.case, *check)
        self.accept("-case", self.case, "-check_case", "-mesh", "other.msh")

    def test_options_of_the_other_solver(self):
        """One rank solves with PETSc. Several ranks name the options that only PETSc takes, and go on."""
        self.assertTrue(self.launcher, "more than one rank needs --mpiexec")
        options = ("-pc_gamg_threshold", "0.02", "-MG_levels_ksp_max_it", "3", "-KSP_rtol", "1e-8")
        for ranks, solver in ((1, "petsc"), (2, "shared_memory")):
            output = f"solver{ranks}"
            done = self.run_program("-case", self.case, "-output", output, *options, "-voltage_top", "0.5", ranks=ranks)
            self.assertEqual(done.returncode, 0, done.stdout)
            self.assertIn(f"\npoisson_solver={solver}", (self.directory / output / "run_config.txt").read_text())
            named = [line.split(":")[-1].split() for line in done.stdout.splitlines() if line.startswith("NOTE:")]
            self.assertEqual(named, [["-mg_levels_ksp_max_it", "-pc_gamg_threshold"]] if ranks > 1 else [], done.stdout)
        done = self.run_program("-case", self.case, "-output", "typo", "-ksp_rtoll", "1e-8", ranks=2)
        self.assertNotEqual(done.returncode, 0)
        self.assertRegex(done.stdout, "Unused options.*-ksp_rtoll")

    def test_misspelled_options(self):
        self.refuse("Unused options.*-stepz", "-case", self.case, "-stepz", "3")
        self.refuse("-case requires filename", "-case", "", "-allow_unused_options", "true")
        self.refuse("Unused options.*-stepz", "-verify_case", "-stepz", "3")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--talus", type=Path, default=Path("build/talus"))
    parser.add_argument("--mpiexec", default="", help="launcher that takes -n RANKS; empty: start the program directly")
    args, rest = parser.parse_known_args()
    CommandLineTests.launcher = shlex.split(args.mpiexec)
    CommandLineTests.talus = str(args.talus.resolve())
    unittest.main(argv=[sys.argv[0], *rest])
