"""Inverse projection guards and compatible candidate containment."""
from copy import deepcopy
from decimal import Decimal
import json
from pathlib import Path
import subprocess
import sys

from flint import arb
from os_photonics.inverse_force import bound
from os_photonics.receiver_witness import replay

bench = Path(__file__).resolve().parents[1]/"benchmarks"
raw = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics",
                               "--python-example", "slit_direction"])
q = json.loads(raw, parse_float=str)
saved = deepcopy(q)
candidate = json.loads((bench/"receiver_proposal.json").read_text())[1]
test = replay(**q, **candidate, common_amplitude_error=".0001", amplitude_change="-.0001")
assert test["compatible"]
for width in ("0", ".001", "-.001"):
    trial = dict(q, study=dict(q["study"], phase_error_rad=width))
    try:
        checked = replay(**trial, **candidate, common_amplitude_error=".0001", amplitude_change="-.0001")
    except ValueError:
        assert width != "0"
    else:
        assert width == "0" and checked["compatible"], "ignored slit phase uncertainty"
for phase, design in zip((0, ".01"), json.loads((bench/"inverse_force.json").read_text())):
    study = deepcopy(q)
    for row, weight in zip(study["study"]["readings"], design["weights"]):
        row["weight"] = weight
    result = bound(**study, common_phase_deg=phase, common_amplitude_error=".0001",
                   multiplier_N=design["multiplier_N"])
    assert Decimal(result["pointing_limit_deg"]) >= abs(Decimal(candidate["offset_deg"]))
    assert test["force_N"] < result["upper_N"] < result["prior_projection_N"]
    assert result["negative"] == (phase == 0)
    if not phase:
        assert result["upper_N"] < arb("-1e-28")
refined = bound(**study, common_phase_deg=".01", common_amplitude_error=".0001",
                multiplier_N=design["multiplier_N"], patch_level_N="-2e-28")
assert refined["negative"] and refined["patch_scale"] < arb(".111")
assert refined["patch_N"] < arb("-1e-25") < refined["upper_N"]
assert test["force_N"] < refined["upper_N"] < arb("-1e-28") < refined["full_N"]
assert refined["patch_curvature_N"] < refined["curvature_N"]
assert q == saved
for bad in (dict(slit_slope=".01"), dict(offset_links=None), dict(gain_error=1)):
    try:
        bound(**dict(q, study=dict(q["study"], **bad)), multiplier_N=0)
    except ValueError:
        pass
    else:
        raise AssertionError("unsupported model accepted")
