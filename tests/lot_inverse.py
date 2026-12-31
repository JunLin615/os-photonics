"""Independent reference exposures determine per-unit spectral mixtures."""
from copy import deepcopy
from fractions import Fraction as Q
from os_photonics.coating_manifest import solve, supplement
from os_photonics.lot_report import rows
from os_photonics.study import record, replay
from os_photonics.utilities import guide

job = guide("coating_manifest")["example"]
job["manifest"] = "unit,spectrum\nA,a1\nB,b1\n"
a = job["spectra"]["a1"]
job["spectra"]["b1"] = dict(a, text=a["text"].replace(",36,", ",35,"))
job["exposure_files"][0] += "B,pump,B,synthetic,false,.00096,.00001\n"
meter = job["protocol"]["detector_files"]["pump"]
header = "wavelength_nm,angle_deg,polarization,reference_W,raw_A,abs_error_A,abs_error_W\n"
power = 1/1024

def sample(response, error=0, wavelength=400):
    return dict(meter, text=header+f"{wavelength},0,s,{power},{power*response},{error},0\n")

meter.update(sample(1))
job["response_shapes"] = {"alt": dict(pump=sample(2))}
config = job["continuous"] = dict(source="synthetic", shared_rows=True,
                                  drift_A=[0,power/8], unit_references={})
request = dict(utility="coating_manifest", arguments=job)
saved = record(deepcopy(request), source="synthetic")
assert saved["result"]["pass_count"] == [0,2]
assert saved["result"]["continuous"]["weight_ranges"]["B"]["alt"] == ["0","1"]
# A slightly uncertain reference on A caps dark drift throughout the lot.
updated = supplement(saved, unit_references=dict(A=dict(pump=sample(1,power/256)),
                                                 B=dict(pump=sample(1.5))))
after = record(updated,source="synthetic")
assert replay(after,atol=0,rtol=0)["matches"]
assert after["result"]["pass_count"] == [2,2]
info = after["result"]["continuous"]
assert info["drift_range_A"] == ["0",str(Q(power)/256)]
assert info["weight_ranges"]["A"]["alt"] == ["0","1/256"]
assert info["weight_ranges"]["B"]["alt"] == ["127/256","1/2"]
assert [r["detector_status"] for r in rows(after,view="operating")] == ["pass"]*4
assert saved["input"]["arguments"]["continuous"]["unit_references"] == {}

config["unit_references"] = dict(A=dict(pump=sample(1,power/256)),B=dict(pump=sample(2.1)))
bad = solve(**job)
assert bad["pass_count"] == [0,2] and bad["continuous"]["references"]["status"] == "inconsistent"
config["unit_references"]["B"]["pump"] = sample(1.5,wavelength=450)
assert solve(**job)["continuous"]["references"]["status"] == "unresolved"

def rejects(fn):
    try:
        fn()
    except ValueError:
        return
    raise AssertionError("expected invalid input")

rejects(lambda: supplement(after,unit_references=dict(A=dict(pump=sample(1.8)))))
config["unit_references"]["B"]["pump"] = sample(1,power/256)
rejects(lambda: solve(**job))
config["unit_references"] = {}
meter.update(sample(1,power/256))
rejects(lambda: solve(**job))
