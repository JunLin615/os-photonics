"""Run with an installed os_photonics package and Node."""
import hashlib
import json
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from os_photonics import solve
from os_photonics.port_measurements import import_portfit


SPEC = {
    "channels": [
        "L",
        "R"
    ],
    "source": "synthetic through",
    "kind": "synthetic",
    "instrument": "simulation",
    "calibration": "identity",
    "length_unit": "um",
    "wave_unit": "sqrt(mW/m)",
    "phase": "exp(+iwt)"
}
CSV = """id,split,channel,wavelength,reference_plane,in_re,in_im,out_re,out_im,sigma
a,fit,R,1,1,0,0,1,0,0.1
a,fit,L,1,0,1,0,0,0,0.1
b,fit,L,1,0,0,0,1,0,0.2
b,fit,R,1,1,1,0,0,0,0.2
c,holdout,L,1,0,1,0,0,-1,0.3
c,holdout,R,1,1,0,-1,1,0,0.3
"""


class PortMeasurements(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / "waves.csv"

    def convert(self, data=CSV, spec=SPEC):
        self.path.write_bytes(data.encode("utf-8-sig"))
        return import_portfit(spec, self.path)

    def test_through(self):
        request = self.convert()
        s = math.sqrt(0.001)
        self.assertEqual(request["reference_planes_nm"], [0, 1000])
        self.assertEqual(request["wavelength_nm"], 1000)
        self.assertEqual(request["phase"], "exp(-iwt)")
        self.assertEqual(request["trials"][0]["csv_lines"], [3, 2])
        self.assertEqual(request["holdout"][0]["incident"], [[s, 0], [0, s]])
        self.assertEqual(request["holdout"][0]["outgoing"], [[0, s], [s, 0]])
        self.assertEqual(request["provenance"]["csv_sha256"],
                         hashlib.sha256(self.path.read_bytes()).hexdigest())
        self.assertEqual(request["provenance"]["kind"], "synthetic")
        spec = self.path.with_suffix(".json")
        spec.write_text(json.dumps(SPEC), encoding="utf-8")
        printed = subprocess.check_output([sys.executable, "-m",
            "os_photonics.port_measurements", str(spec), str(self.path)])
        self.assertEqual(json.loads(printed), request)
        result = solve(request)["result"]
        self.assertEqual(result["rank"], 2)
        self.assertAlmostEqual(result["heldout_rms"], 0)
        self.assertAlmostEqual(result["S"][1][0][0], 1)
        self.assertAlmostEqual(result["validation"][0]["comparison_sigma"],
                               s * math.sqrt(0.14))

    def test_unweighted(self):
        data = "\n".join(row.rsplit(",", 1)[0] for row in CSV.splitlines())
        request = self.convert(data, dict(SPEC, phase="exp(-iwt)",
                                          wave_unit="sqrt(W/m)", length_unit="nm"))
        self.assertEqual(request["holdout"][0]["incident"][1], [0, -1])
        self.assertEqual(request["reference_planes_nm"], [0, 1])
        self.assertNotIn("sigma", request["trials"][0])

    def test_reject(self):
        for data in (CSV + CSV.splitlines()[1], CSV.replace("sigma", "in_re"),
                     CSV.replace("c,holdout,R", "c,fit,R"),
                     CSV.replace("a,fit,L,1,0", "a,fit,L,2,0"),
                     CSV.replace("a,fit,L,1,0", "a,fit,L,1,1"),
                     CSV.replace("c,holdout,R,1,1,0,-1", "c,holdout,R,1,1,0,0"),
                     CSV.replace("0.2", "nan"), CSV.replace("0.1", "0.2", 1),
                     CSV.replace("R,1,1", "X,1,1"), CSV.replace("0.1", "0.1,0"),
                     "\n".join(CSV.splitlines()[:-1]), CSV.split("c,holdout")[0]):
            with self.subTest(data=data), self.assertRaises(ValueError):
                self.convert(data)
        for bad in (dict(phase="unknown"), dict(wave_unit="W"), dict(kind=""),
                    dict(channels=["R", "R"]), dict(source="")):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                self.convert(spec=dict(SPEC, **bad))


if __name__ == "__main__":
    unittest.main()
