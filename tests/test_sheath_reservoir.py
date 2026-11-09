"""Run on a compute node with sheath_model installed/on PYTHONPATH."""
import importlib.util
import math
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("prepare_reservoir", ROOT / "scripts/prepare_sheath_reservoir.py")
prep = importlib.util.module_from_spec(spec)
spec.loader.exec_module(prep)


class ReservoirPreparation(unittest.TestCase):
    def args(self, *options):
        return prep.parser().parse_args(["unused.opts", "--height", "50", *options])

    def test_upper_type_a_flux_and_units(self):
        text, data = prep.prepare(self.args())
        phi, ne = data["potential_v"], data["ambient_electron_density_m3"]
        self.assertAlmostEqual(data["surface_potential_v"], 7.04783316244794, places=7)
        self.assertLess(abs(phi + .04505), .0001)
        e, i, emitted = data["components"]
        # For zero drift on A's upper branch, incoming distribution is exactly
        # Ne*exp(phi/Te) times the untruncated inward half Maxwellian.
        self.assertAlmostEqual(e["maxwellian_density_m3"] / ne, math.exp(phi/10), places=12)
        self.assertAlmostEqual(i["inward_flux_m2s"], 5e6*4e5, places=3)
        self.assertEqual(emitted["inward_flux_m2s"], 0)
        self.assertIn("-reservoir_11_potential", text)
        self.assertNotIn("-species_0_density ", text)
        self.assertNotIn("-species_0_temperature ", text)
        self.assertAlmostEqual(data["length_scale_m"], 10.513181590800293, places=10)

    def test_returning_secondary_population(self):
        text, data = prep.prepare(self.args("--height", "5", "--emission-kind", "secondary",
                                             "--electron-species", "4", "--ion-species", "6",
                                             "--emitted-species", "7", "--reference-temperature", "20"))
        emitted = data["components"][2]
        self.assertEqual(emitted["component"], "secondary")
        self.assertGreater(emitted["inward_flux_m2s"], 0)
        self.assertAlmostEqual(emitted["inward_flux_m2s"], emitted["maxwellian_density_m3"] *
                               math.sqrt(prep.QE*2.2/prep.ME/(2*math.pi)), delta=.01)
        self.assertIn("-species_7_inflow_tags 11", text)
        values = dict(line.split(maxsplit=1) for line in text.splitlines() if line.startswith("-"))
        for component in values["-species_7_inflow_temperature"].split(","):
            self.assertAlmostEqual(float(component), .11, places=15)

    def test_input_rejection(self):
        for options in [("--density", "nan"), ("--height", "-1"), ("--ion-temperature", "-1"),
                        ("--tag", "30"), ("--ion-species", "0"), ("--reference-temperature", "0")]:
            with self.subTest(options=options), self.assertRaises(ValueError):
                prep.prepare(self.args(*options))

    def test_no_profile_extrapolation(self):
        with self.assertRaises(ValueError):
            prep.prepare(self.args("--height", "1000000"))


if __name__ == "__main__":
    unittest.main()
