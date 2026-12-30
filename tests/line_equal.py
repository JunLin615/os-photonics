"""A fixed calibration and identical Poisson laws can hide opposing forces."""
import json
from pathlib import Path
from os_photonics.line_report import solve

request = json.loads((Path(__file__).resolve().parents[1]/"examples/line_equal.json").read_text())
result = solve(**request)
assert result["status"] == "unresolved"
report = result["alternatives"]
assert report["reversed_profiles"] == [0]
for channel in report["shared_calibration"]["channels"]:
    for arm in channel["arms"]:
        a, b = arm["light_means"]
        assert a == b
test = report["fixed_pair_likelihood"]
assert test["log_ratio"] == test["negative_log_affinity"] == 0
assert test["sufficient_repetitions"] is None
assert all(row["worst_error_lower"] == .5 for row in test["bounds"])
