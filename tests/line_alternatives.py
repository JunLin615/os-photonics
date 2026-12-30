"""Installed candidate replay, minimal dependency and wrong-dose control."""
import json
from pathlib import Path
import sys
from os_photonics.line_report import solve, _compare

request = json.loads((Path(__file__).resolve().parents[1]/"examples/line_alternatives.json").read_text())
out = solve(**request)
if sys.argv[1:] == ["--minimal"]:
    assert out == dict(status="missing_dependency", package="python-flint")
    sys.exit()
assert out["status"] == "unresolved"
report = out["alternatives"]
assert report["status"] == "reversal" and report["reversed_profiles"] == [0]
assert report["shared_calibration"]["status"] == "compatible"
test = report["fixed_pair_likelihood"]
assert test["negative_log_affinity"] > 0 and test["log_ratio"] is not None
assert [b["repetitions"] for b in test["bounds"]] == [1, 2, 4, 16]
assert [r["signs"] for r in report["candidates"]] == [[1, -1], [-1, -1]]
args = dict(frame=request["frame"], limits=out["sign_test"]["limits"], bits=224,
            basis=None, **request["alternatives"])
wrong = _compare(**dict(args, nominal_counts=2000000))
assert wrong["status"] == "not_demonstrated"
assert wrong["shared_calibration"]["status"] == "incompatible"
assert wrong["fixed_pair_likelihood"] is None
assert all(row["status"] == "incompatible" for row in wrong["candidates"])
for bad in (dict(mixing=".24"), dict(bias="-.048"), dict(spectra=[])):
    try:
        _compare(**dict(args, **bad))
    except ValueError:
        continue
    raise AssertionError(bad)
print(json.dumps(out, allow_nan=False))
