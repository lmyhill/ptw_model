import csv
import json
from pathlib import Path
import tempfile
import unittest

import ptw_model


ROOT = Path(__file__).resolve().parents[1]


class PTWModelTests(unittest.TestCase):
    def setUp(self):
        self.config = json.loads((ROOT / "config.json").read_text(encoding="utf-8"))
        self.config["sweep"] = {}

    def test_flow_stress_starts_at_yield_and_relaxes_to_saturation(self):
        material = self.config["material"]
        simulation = self.config["simulation"]
        initial = ptw_model.flow_stress(0, material, simulation["temperature"], simulation["strain_rate"])
        late = ptw_model.flow_stress(100, material, simulation["temperature"], simulation["strain_rate"])
        self.assertAlmostEqual(initial, material["yield_strength_initial"])
        self.assertGreater(initial, late)
        self.assertAlmostEqual(late, material["saturation_strength_initial"], places=8)

    def test_stress_strain_curve_contains_elastic_and_plastic_points(self):
        points = ptw_model.stress_strain_curve(self.config)
        self.assertEqual(len(points), self.config["simulation"]["steps"] + 2)
        self.assertEqual(points[0]["stress"], 0)
        self.assertGreater(points[1]["stress"], 0)
        self.assertEqual(points[-1]["plastic_strain"], self.config["simulation"]["maximum_plastic_strain"])
        self.assertTrue(all(point["strain"] >= 0 and point["stress"] >= 0 for point in points))

    def test_sweep_expands_cartesian_product(self):
        self.config["sweep"] = {
            "simulation.temperature": [300, 600],
            "simulation.strain_rate": [1, 10, 100],
        }
        runs = list(ptw_model.expand_sweep(self.config))
        self.assertEqual(len(runs), 6)
        self.assertEqual(runs[-1][1]["simulation"]["temperature"], 600)
        self.assertEqual(runs[-1][1]["simulation"]["strain_rate"], 100)

    def test_run_writes_csv_plots_and_manifest(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            output = Path(temporary_directory) / "results"
            self.config["sweep"] = {"simulation.temperature": [300, 600]}
            self.config["output_directory"] = str(output)
            config_path = Path(temporary_directory) / "config.json"
            config_path.write_text(json.dumps(self.config), encoding="utf-8")

            ptw_model.run(config_path)

            self.assertTrue((output / "run_001.csv").is_file())
            self.assertIn("<svg", (output / "stress_strain_sweep.svg").read_text(encoding="utf-8"))
            manifest = json.loads((output / "manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(len(manifest), 2)
            with (output / "run_001.csv").open(newline="", encoding="utf-8") as csv_file:
                self.assertEqual(len(list(csv.DictReader(csv_file))), self.config["simulation"]["steps"] + 2)

    def test_invalid_nonpositive_strain_rate_is_rejected(self):
        self.config["simulation"]["strain_rate"] = 0
        with self.assertRaisesRegex(ValueError, "strain_rate"):
            ptw_model.validate_config(self.config)


if __name__ == "__main__":
    unittest.main()
