"""Acceptance on short reviewed-solver fixtures, opt-in via PLASMASIM_FIXTURES."""
from pathlib import Path
import csv
import json
import os
import subprocess
import sys
import tempfile
import unittest

import h5py
import numpy as np
from PIL import Image

import plasmasim
from plasmasim.compare import compare


@unittest.skipUnless(os.environ.get("PLASMASIM_FIXTURES"), "set PLASMASIM_FIXTURES to the solver fixture directory")
class SolverFixtures(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.root = Path(os.environ["PLASMASIM_FIXTURES"])
        cls._temporary = tempfile.TemporaryDirectory()
        cls.figures = Path(os.environ.get("PLASMASIM_FIGURES", cls._temporary.name))
        cls.figures.mkdir(parents=True, exist_ok=True)
        cls.metrics = {}

    @classmethod
    def tearDownClass(cls):
        (cls.figures / "acceptance.json").write_text(json.dumps(cls.metrics, indent=2, allow_nan=False) + "\n")
        cls._temporary.cleanup()

    def test_linear_solver_points_cuts_lines_and_means(self):
        state = plasmasim.open(self.root / "linear").states[-1]
        bounds = state.mesh.bounds
        lower, upper = bounds[:, 2]
        bottom, top = state.config["voltage_bottom"], state.config["voltage_top"]

        def exact(points):
            return bottom + (top - bottom) * (np.asarray(points)[..., 2] - lower) / (upper - lower)

        points = np.random.default_rng(19).uniform(bounds[0], bounds[1], (101, 3))
        errors = {"points": float(np.max(np.abs(state.sample(points) - exact(points))))}
        for options in (dict(axis="y", value=.43), dict(origin=bounds.mean(axis=0), normal=[1, 2, 3])):
            section = state.slice(**options)
            errors[str(options)] = float(np.max(np.abs(section.values - exact(section.triangles))))
        line = state.line([.13, .37, lower], [.86, .71, upper], n=333)
        errors["line"] = float(np.max(np.abs(line.values - exact(line.points))))
        heights = np.linspace(lower, upper, 7)
        means = state.horizontal_average(heights)
        errors["mean"] = float(np.max(np.abs(means["mean"] - (bottom + (top - bottom) * (heights - lower) / (upper - lower)))))
        self.metrics["linear_errors"] = errors
        self.assertLess(max(errors.values()), 3e-13)
        state.validate_xdmf()

    def test_floating_body_integrated_surface_charge(self):
        run = plasmasim.open(self.root / "floating")
        state = run.states[-1]
        values = {}
        for tag, charge in zip(state.floating["tag"], state.floating["charge"]):
            integrated = state.surface.integrated_charge(int(tag))
            diagnostic = run.timeseries[f"floating_{tag}_charge"][-1]
            np.testing.assert_allclose(integrated, diagnostic, atol=2e-9, rtol=1e-9)
            self.assertEqual(charge, diagnostic)
            values[str(tag)] = dict(surface_charge=integrated, diagnostics_charge=float(diagnostic), difference=float(integrated - diagnostic))
        self.metrics["floating"] = values

    def test_surface_ledger_matches_csv_and_face_totals(self):
        run = plasmasim.open(self.root / "driven")
        state = run.states[-1]
        with (self.root / "driven/surface.csv").open() as stream:
            raw = list(csv.DictReader(stream))
        self.assertEqual(run.surface_ledger.nrows, len(raw))
        for name in ("absorbed_charge_total", "photo_charge_total", "thermal_charge_total"):
            np.testing.assert_array_equal(run.surface_ledger[name], [float(row[name]) for row in raw])
        with h5py.File(state.path) as f:
            nf, ns, ne = len(f["surface/id"]), int(f["surface/schema"][1]), int(f["surface/schema"][2])
            tags = f["surface/tag"][()]
            charges = f["surface/total_charge"][()].reshape(nf, ns, ne)
            counts = f["surface/total_count"][()].reshape(nf, ns, ne)
        events = ("absorbed", "reflected", "secondary", "photo", "thermal", "escaped", "injected")
        maximum = 0.
        for row in raw:
            if int(row["step"]) != state.step:
                continue
            si, tag = int(row["species"]), int(row["tag"])
            for event, name in enumerate(events):
                q = charges[tags == tag, si, event].sum()
                maximum = max(maximum, abs(q - float(row[f"{name}_charge_total"])))
                self.assertEqual(int(counts[tags == tag, si, event].sum()), int(row[f"{name}_count_total"]))
        self.assertLess(maximum, 1e-13)
        history = run.surface_history(30)
        for i, step in enumerate(history["step"]):
            rows = [r for r in raw if int(r["step"]) == step and int(r["tag"]) == 30]
            net = sum(float(r["absorbed_charge"]) - sum(float(r[f"{e}_charge"]) for e in ("secondary", "photo", "thermal")) for r in rows)
            self.assertAlmostEqual(history["current"][i], net / run.config["dt"], places=12)
        self.metrics["surface_ledger_max_error"] = maximum

    def test_rank_independence_and_restart_join(self):
        report = compare(self.root / "dielectric1", self.root / "dielectric4", atol=1e-9, rtol=1e-8)
        self.metrics["rank_compare"] = report
        self.assertTrue(report["passed"], report["differences"])
        chain = plasmasim.open([self.root / "dielectric1", self.root / "restart"])
        np.testing.assert_array_equal(chain.timeseries["step"], np.arange(5))
        self.assertEqual(chain.states.steps, (0, 1, 2, 3, 4))
        original = plasmasim.open(self.root / "dielectric1")
        np.testing.assert_allclose(chain.timeseries["q_surface"], original.timeseries["q_surface"], atol=1e-12)
        boundary = chain.surface_ledger.select(step=2)
        np.testing.assert_array_equal(boundary["absorbed_charge"], original.surface_ledger.select(step=2)["absorbed_charge"])

    def test_shadow_and_reservoir_metadata(self):
        shadow = plasmasim.open(self.root / "shadow").states[-1]
        lit = shadow.surface.select(30).lit_fraction
        self.assertEqual(lit.min(), 0)
        self.assertEqual(lit.max(), 1)
        reservoir = plasmasim.open(self.root / "reservoir")
        self.assertGreater(reservoir.reservoir.nrows, 0)
        self.assertGreater(reservoir.reservoir["updates"].max(), 0)
        self.assertEqual(reservoir.states[-1].mesh.periodic, (True, True, False))
        self.metrics["shadow_lit_range"] = [float(lit.min()), float(lit.max())]
        self.metrics["reservoir_rows"] = reservoir.reservoir.nrows

    def test_all_cli_commands_headless(self):
        entry = Path(sys.executable).with_name("plasmasimx")
        command = [str(entry)] if entry.exists() else [sys.executable, "-m", "plasmasim"]
        cases = [
            ("info.png", ["info", "dielectric1"]),
            ("timeseries.png", ["timeseries", "dielectric1", "--columns", "q_plasma,q_surface,field_energy"]),
            ("floating_history.png", ["timeseries", "floating", "--table", "floating"]),
            ("reservoir.png", ["timeseries", "reservoir", "--table", "reservoir", "--columns", "measured_density,flux_scale,target_density"]),
            ("slice.png", ["slice", "linear", "--axis", "y", "--value", ".43"]),
            ("slice_si.png", ["slice", "linear", "--axis", "y", "--si", "--density-m3", "5e6", "--temperature-ev", "10"]),
            ("periodic.png", ["slice", "reservoir", "--axis", "z", "--value", ".5", "--field", "Ez", "--images", "1"]),
            ("profile.png", ["profile", "linear", "--start", ".1,.2,0", "--end", ".8,.7,1"]),
            ("mean.png", ["profile", "linear", "--mean", "--samples", "7"]),
            ("surface3d.png", ["surface", "dielectric1", "--tag", "30", "--field", "sigma"]),
            ("shadow_top.png", ["surface", "shadow", "--tag", "30", "--field", "lit_fraction", "--top"]),
            ("floating_surface.png", ["surface", "floating", "--tag", "12", "--field", "potential"]),
            ("surface_history.png", ["surface", "driven", "--tag", "30", "--history"]),
            ("velocity.png", ["particles", "driven", "--species", "0", "--kind", "velocity"]),
            ("density.png", ["particles", "dielectric1", "--species", "0", "--kind", "density", "--bins", "6"]),
            ("phase.png", ["particles", "dielectric1", "--kind", "phase", "--max-particles", "100"]),
            ("slice.gif", ["animate", "driven", "--axis", "y"]),
            ("surface.gif", ["animate", "shadow", "--kind", "surface", "--tag", "30", "--top"]),
            ("compare.png", ["compare", "dielectric1", "dielectric4"]),
        ]
        results = []
        for filename, args in cases:
            with self.subTest(command=args):
                output = self.figures / filename
                result = subprocess.run(command + args + ["-o", str(output)], cwd=self.root,
                                        text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                        env={**os.environ, "MPLBACKEND": "Agg", "PYTHONDONTWRITEBYTECODE": "1"}, timeout=180)
                (self.figures / (filename + ".log")).write_text(result.stdout + result.stderr)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertGreater(output.stat().st_size, 1000)
                with Image.open(output) as image:
                    pixels = np.array(image.convert("RGB"))
                    std = float(pixels.std())
                    self.assertGreater(std, 1)
                    frames = getattr(image, "n_frames", 1)
                    if filename.endswith("gif"):
                        self.assertGreater(frames, 1)
                    results.append(dict(file=filename, bytes=output.stat().st_size, pixel_std=std, frames=frames))
        self.metrics["cli_images"] = results


if __name__ == "__main__":
    unittest.main()
