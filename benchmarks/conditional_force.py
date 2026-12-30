"""Ball replay of the fixed 90-degree shared-pointing projection."""
from decimal import Decimal
import json
import subprocess
import sys

from flint import ctx
from os_photonics.conditional_force import upper

if __name__ == "__main__":
    raw = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics",
                                   "--python-example", "slit_direction"])
    case = json.loads(raw, parse_float=Decimal)
    with ctx.workprec(192):
        for multiplier in (0, "7.851853078648877e-19"):
            result = upper(**case, multiplier_N=multiplier)
            print("multiplier", multiplier, "terms N", result["terms_N"])
            print("upper N", result["upper_N"], "negative", result["negative"])
