"""Post-hoc inverse-gain replay at a fixed amplitude allowance."""
import json
from decimal import Decimal
from pathlib import Path
import subprocess
import sys

from flint import arb
from os_photonics.force_projection import propose
from os_photonics.inverse_force import bound

raw = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics",
                               "--python-example", "slit_direction"])
case = json.loads(raw, parse_float=Decimal)
path = Path(__file__).with_suffix(".json")
if sys.argv[1:] == ["--propose"]:
    print(json.dumps([propose(**case, common_phase_deg=p, common_amplitude_error=".0001",
                              inverse_gain=True, directions=256) for p in (0, ".01")], indent=2))
else:
    for p, design in zip((0, ".01"), json.loads(path.read_text())):
        for row, weight in zip(case["study"]["readings"], design["weights"]):
            row["weight"] = weight
        result = bound(**case, common_phase_deg=p, common_amplitude_error=".0001",
                       multiplier_N=design["multiplier_N"], patch_level_N="-2e-28")
        print(p, result, result["upper_N"] < arb("-1e-28"))
