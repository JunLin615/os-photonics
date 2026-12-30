"""Post-hoc projection proposal and independent outward-rounded replay."""
from decimal import Decimal
import json
from pathlib import Path
import subprocess
import sys

from flint import arb, ctx
from os_photonics.conditional_force import upper


if __name__ == "__main__":
    raw = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics",
                                   "--python-example", "slit_direction"])
    q = json.loads(raw, parse_float=Decimal)
    if sys.argv[1:] == ["--propose"]:
        from os_photonics.force_projection import propose
        result = propose(**q, common_amplitude_error="1e-4", common_phase_deg=".01")
        print(json.dumps(result, indent=2))
    else:
        design = json.loads(Path(__file__).with_suffix(".json").read_text())
        for row, weight in zip(q["study"]["readings"], design["weights"]):
            row["weight"] = weight
        with ctx.workprec(192):
            for phase in (0, ".01"):
                for amplitude in ("5e-5", "1e-4", "2e-4", "1e-3"):
                    result = upper(**q, multiplier_N=design["multiplier_N"],
                                   common_phase_deg=phase, common_amplitude_error=amplitude)
                    print(phase, amplitude, result["upper_N"], result["upper_N"] < arb("-1e-28"))
