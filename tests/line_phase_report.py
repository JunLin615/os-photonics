"""Raw installed replay plus independent command process."""
import json
from pathlib import Path
import subprocess
import sys
from os_photonics.line_report import solve

case = json.loads((Path(__file__).resolve().parents[1]/"examples/line_equal.json").read_text())
setting = dict(width_range=["0", ".002"], phase_radius_rad=".001", slope=".001",
               bias_range=["-.051", "-.049"], mixing_range=[".249", ".251"])
case["alternatives"]["kernel_challenge"] = setting
out = solve(**case)
raw = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.line_report"],
                              text=True, input=json.dumps(case))
assert json.loads(raw) == out
report = out["alternatives"]["kernel_challenge"]
assert all(report[k] == v for k, v in setting.items())
assert out["alternatives"]["status"] == "reversal"
assert [p["signs"] for p in report["profiles"]] == [[0, 1], [-1, -1]]
