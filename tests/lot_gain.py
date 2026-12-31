"""Two individually plausible exposures cannot both agree at one gain."""
from math import isclose
from os_photonics.coating_manifest import solve
from os_photonics.coating_lot import solve as screen
from os_photonics.utilities import guide
from os_photonics.study import record, replay

job = guide("coating_manifest")["example"]
job["manifest"] = "unit,spectrum\nA,a1\nB,b1\n"
a = job["spectra"]["a1"]
job["spectra"]["b1"] = dict(a, text=a["text"].replace(",36,", ",35,"))
job["exposure_files"][0] += "B,pump,another,synthetic,false,.0008,.00001\n"
job["shared_gain"] = dict(source="synthetic scale", interval=[.9,1.4])
report = solve(**job)
assert report["status"] == "fail" and report["pass_count"] == [0,1]
for u, center in zip(report["units"], [1,1.25]):
    assert u["status"] == "unresolved"
    assert u["possible"] == [u["guaranteed"]]
    lo, hi = u["guaranteed"]["interval"]
    assert isclose((lo+hi)/2, center) and isclose(hi-lo, .00002/.00064)
assert replay(record(dict(utility="coating_manifest", arguments=job), source="synthetic"),
              atol=0, rtol=0)["matches"]
job["shared_gain"]["interval"] = [.99,1.01]
assert solve(**job)["pass_count"] == [1,1]
job["protocol"]["detector_files"]["pump"]["saturation_A"] = .0011
job["exposure_files"] = []
job["required_holdouts"] = []
job["shared_gain"]["interval"] = [1,2]
assert solve(**job)["units"][0]["guaranteed"]["upper_open"]

lot = guide("coating_lot")["example"]
meter = dict(source="ideal", min_A=.0005)
band = lot["protocol"]["receiver"]["bands"][0]
band["detector"] = meter
gain = dict(source="calibration", interval=[.5,1])
r = screen(**lot, shared_gain=gain)
assert r["pass_count"] == [0,2] and not r["units"][0]["guaranteed"]
band["rays"][0]["responsivity_A_per_W"] = 1
r = screen(**lot, shared_gain=gain)
assert isclose(r["units"][0]["guaranteed"]["interval"][0], .0005/.00064)

# A common interval can also certify at least one pass without identifying it.
job = guide("coating_manifest")["example"]
job["manifest"] = "unit,spectrum\nA,a1\nB,b1\n"
job["spectra"]["b1"] = dict(a, text=a["text"].replace(",36,", ",35,"))
job["min_pass"] = 1
job["exposure_files"][0] = job["exposure_files"][0].replace(".00001", ".00009")
job["exposure_files"][0] += "B,pump,meter B,synthetic,false,.0008,.00009\n"
r = solve(**job, shared_gain=dict(source="scale", interval=[.95,1.3]))
assert all(u["status"] == "unresolved" for u in r["units"])
assert r["pass_count"] == [1,2] and r["status"] == "pass"
