"""Interval response and simultaneous bounds in continuous lot transfer."""
from os_photonics.coating_manifest import solve
from os_photonics.study import record, replay
from os_photonics.utilities import guide

job = guide("coating_manifest")["example"]
job["manifest"] = "unit,spectrum\nA,a1\n"
job["min_pass"] = 1
job["spectra"].pop("b1")
meter = job["protocol"]["detector_files"]["pump"]
header = "wavelength_nm,angle_deg,polarization,reference_W,raw_A,abs_error_A,abs_error_W\n"
meter["text"] = header + "400,0,s,.001,.001,.0001,0\n"
job["response_shapes"] = {"alt": dict(pump=dict(meter, text=header+"400,0,s,.001,.0011,.0001,0\n"))}
job["continuous"] = dict(source="synthetic", drift_A=[0,.00001])
# t=0 allows [576,704] uA, t=1 allows [640,768] uA.
assert solve(**job)["pass_count"] == [0,1]
observed = job["exposure_files"][0]
job["exposure_files"] = [observed.replace(".00001", ".00015")]
assert solve(**job)["pass_count"] == [1,1]
job["exposure_files"] = [observed.replace(".00064", ".00081")]
assert solve(**job)["pass_count"] == [0,0]
job["exposure_files"] = [observed]
band = job["protocol"]["receiver"]["bands"][0]
band["detector"] = dict(min_A=.00066)
# The holdout permits <= 650 uA. The two limits separately overlap
# the predicted interval, but no one signal satisfies both.
assert solve(**job)["pass_count"] == [0,0]
band["detector"] = dict(min_A=.00064)
ref = dict(meter, text=header + "400,0,s,.001,.00115,.000001,0\n")
job["continuous"]["references"] = {"pump":ref}
saved = record(dict(utility="coating_manifest", arguments=job), source="synthetic")
assert saved["result"]["continuous"]["references"]["status"] == "outer_only"
assert saved["result"]["pass_count"] == [0,1]
assert replay(saved, atol=0, rtol=0)["matches"]
ref["text"] = header + "400,0,s,.001,.00125,.000001,0\n"
assert solve(**job)["continuous"]["references"]["status"] == "inconsistent"
