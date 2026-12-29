"""Run with python tests/ellipsometry_csv.py from a source checkout."""
import hashlib
import math
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from os_photonics import solve
from os_photonics.ellipsometry import read_ellipsometry, samples


class EllipsometryCSV(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.path = Path(directory.name) / "table.csv"

    def read(self, data, **changes):
        options = dict(source="generated", specimen="glass", instrument="ideal",
                       kind="synthetic", wavelength_unit="nm", angle_unit="deg",
                       split="fit", reference="tangential")
        self.path.write_bytes(data.encode("utf-8"))
        return read_ellipsometry(self.path, **{**options, **changes})

    def test_normal_incidence(self):
        data = ("\ufeffwavelength,angle,psi,sigma_psi,delta,sigma_delta\r\n"
                f"0.5,0,{math.pi/4},{math.radians(1)},{math.radians(359)},{math.radians(.5)}\r\n"
                "0.55,0,,,,\r\n")
        fit = self.read(data, wavelength_unit="um", angle_unit="rad")
        check = self.read("wavelength,angle,psi,sigma_psi\n600,0,44,1\n", split="holdout")
        rows = samples(fit, check)
        obs = rows[0]["observation"]
        self.assertEqual(obs["id"], hashlib.sha256(data.encode()).hexdigest() + "/2")
        self.assertEqual(obs["input_angle_unit"], "rad")
        self.assertEqual(obs["reference"], "tangential")
        self.assertAlmostEqual(obs["delta_deg"], 359)
        self.assertEqual(rows[0]["wavelength_nm"], 500)
        self.assertNotIn("observation", rows[1])
        self.assertEqual(rows[1]["provenance"]["missing"], ["psi", "delta"])
        self.assertEqual(rows[2]["observation"]["missing"], ["delta"])
        result = solve(dict(task="ellipsometry", stack={"substrate_n": 1.5},
                            reference="ray", samples=rows))["result"]
        self.assertEqual(len(result["samples"]), 3)
        self.assertEqual(len(result["residuals"]), 3)
        self.assertAlmostEqual(result["residuals"][1]["residual_deg"], 1)
        self.assertAlmostEqual(result["fit_score"], 4)
        self.assertAlmostEqual(result["holdout_score"], 1)

    def test_leakage(self):
        data = "wavelength,angle,delta,sigma_delta\n500,45,180,1\n"
        fit = self.read(data)
        with self.assertRaisesRegex(ValueError, "duplicate raw"):
            samples(fit, self.read(data, source="copy", split="holdout"))
        alternate = self.read(f"wavelength,angle,psi,sigma_psi\n.5,{math.pi/4},.7,.01\n",
                              split="holdout", angle_unit="rad", wavelength_unit="um")
        with self.assertRaisesRegex(ValueError, "shared across"):
            samples(fit, alternate)

    def test_invalid(self):
        header = "wavelength,angle,psi,sigma_psi\n"
        for body in ("", "1,90,1,1", "1,0,91,1", "1,0,1,0", "1,0,1,",
                     "1,0,,1", "1,0,nan,1", "1,0,1", "1,0,1,1\n1,0,2,1"):
            with self.subTest(body=body), self.assertRaises(ValueError):
                self.read(header + body)
        for key in ("reference", "split", "kind", "source", "angle_unit", "wavelength_unit"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                self.read(header + "500,0,45,1", **{key: ""})


if __name__ == "__main__":
    unittest.main()
