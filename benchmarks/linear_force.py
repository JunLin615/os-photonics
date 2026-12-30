"""Common linear slit weighting at opposed quadratures."""
from decimal import Decimal
import json
from pathlib import Path
import subprocess
import sys

from flint import arb
from os_photonics.inverse_force import bound_linear


def request():
    raw = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics",
                                   "--python-example", "slit_direction"])
    q = json.loads(raw, parse_float=Decimal)
    design = json.loads(Path(__file__).with_name("inverse_force.json").read_text())[1]
    for row, weight in zip(q["study"]["readings"], design["weights"]):
        row["weight"] = weight
    q["study"].update(slit_slope=0, slope_error=".01", shared_slope=True)
    return dict(q, multiplier_N=design["multiplier_N"], common_phase_deg=".01",
                common_amplitude_error=".0001", patch_level_N="-2e-28")


if __name__ == "__main__":
    result = bound_linear(**request())
    print(result, result["upper_N"] < arb("-1e-28"))
