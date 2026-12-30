"""Exact decimal disk tests and outward-rounded replay of stored local proposals."""
import json
from pathlib import Path
import subprocess
import sys

from flint import arb
from os_photonics.receiver_witness import replay

raw = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics",
                               "--python-example", "slit_direction"])
proposals = json.loads(Path(__file__).with_name("receiver_proposal.json").read_text())
for allow, candidate in enumerate(proposals):
    q = json.loads(raw, parse_float=str)
    if not allow:
        q["study"].update(observation_error=0, differential_gain=0, differential_offset_deg=0)
    result = replay(**q, amplitude_change="-.0001", common_amplitude_error=".0001", **candidate)
    print("allow", bool(allow), "force N", result["force_N"], "slack", result["slack"],
          "compatible", result["compatible"],
          "positive witness", result["compatible"] and result["force_N"] > arb("1e-28"))
    if not result["compatible"]:
        raise ArithmeticError("incompatible stored proposal")
