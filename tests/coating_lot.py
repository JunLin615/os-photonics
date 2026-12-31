"""One lot, separate finished parts, one common witness, no inferred production yield."""
import json
import subprocess
import sys
from copy import deepcopy
from os_photonics.coating_lot import solve
from os_photonics.study import record, replay
from os_photonics.utilities import guide

job = guide("coating_lot")["example"]
result = solve(**job)
assert result["status"] == "unresolved" and result["pass_count"] == [1,2]
assert [u["status"] for u in result["units"]] == ["pass","fail","unresolved"]
assert json.loads(subprocess.check_output(
    [sys.executable,"-I","-m","os_photonics.coating_lot"],
    input=json.dumps(job),text=True)) == result
assert replay(record(dict(utility="coating_lot",arguments=job),source="synthetic"),
              atol=0,rtol=0)["matches"]
assert solve(**dict(job,min_pass=1))["status"] == "pass"
assert solve(**dict(job,min_pass=3))["status"] == "fail"
repeated = deepcopy(job)
repeated["records"]["C"] = repeated["records"]["A"]
r = solve(**repeated)
assert r["duplicates"][0]["units"] == ["A","C"] and r["pass_count"] == [0,2]
empty = deepcopy(job)
empty["protocol"]["design"]["candidates"][0]["stack"]["layers"][0]["thickness_nm"] = 500
assert solve(**empty)["pass_count"] == [0,3]
for bad in [dict(kind="measured"),dict(roster=["A","B","B"]),dict(min_pass=0)]:
    try:
        solve(**dict(job,**bad))
    except ValueError:
        continue
    raise AssertionError(bad)

held = deepcopy(job)
held["required_holdouts"] = ["pump"]
pump = held["protocol"]["receiver"]["bands"][0]
pump["rays"][0]["responsivity_A_per_W"] = 1
pump["detector"] = dict(source="synthetic")
assert solve(**held)["units"][0]["reason"] == "missing_detector_holdout"
held["records"]["A"]["holdouts"] = {"pump":dict(source="synthetic",
    kind="synthetic",raw_A=.00064,tolerance_A=.00001)}
assert solve(**held)["pass_count"] == [1,2]
