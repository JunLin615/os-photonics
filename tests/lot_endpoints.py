"""Synthetic per-part mixtures with and without common endpoint errors."""
from os_photonics.coating_manifest import solve
from os_photonics.study import record, replay
from os_photonics.utilities import guide
from os_photonics.lot_report import rows

job = guide("coating_manifest")["example"]
job["manifest"] = "unit,spectrum\nA,a1\nB,b1\n"
a = job["spectra"]["a1"]
job["spectra"]["b1"] = dict(a, text=a["text"].replace(",36,", ",35,"))
meter = job["protocol"]["detector_files"]["pump"]
header = "wavelength_nm,angle_deg,polarization,reference_W,raw_A,abs_error_A,abs_error_W\n"
meter["text"] = header + "400,0,s,.001,.001,.0001,0\n"
job["response_shapes"] = {"alt": dict(pump=dict(meter,text=header+"400,0,s,.001,.0011,.0001,0\n"))}
job["exposure_files"][0] += "B,pump,B,synthetic,false,.00076,.00001\n"
config = job["continuous"] = dict(source="synthetic", drift_A=[0,0], shared_rows=True,
    unit_weights=dict(A=dict(baseline=1,alt=0),B=dict(baseline=0,alt=1)))
assert solve(**job)["pass_count"] == [0,2]
config["endpoint_groups"] = dict(baseline="meter",alt="meter")
request = dict(utility="coating_manifest", arguments=job)
from copy import deepcopy
saved = record(deepcopy(request), source="synthetic")
assert saved["result"]["pass_count"] == [0,1]
assert replay(saved, atol=0, rtol=0)["matches"]
r = list(rows(saved,view="operating"))
for i in (0,2):
    assert abs(r[i+1]["signal_A"]-r[i]["signal_A"]-.000064) < 1e-15
    assert sum(row["detector_status"]=="pass" for row in r[i:i+2]) == r[i]["count"]
config["reference_weights"] = dict(baseline=1,alt=1)
config["references"] = dict(pump=dict(meter,text=header+"400,0,s,.001,.00105,.000001,0\n"))
assert solve(**job)["pass_count"] == [1,1]

from os_photonics.coating_manifest import supplement
updated = supplement(saved, blend_references=config["references"], reference_weights=config["reference_weights"])
assert solve(**updated["arguments"])["pass_count"] == [1,1]
# Only B has a nonzero weight on a shape covering the requested ray.
config.pop("reference_weights")
config.pop("references")
meter["text"] = meter["text"].replace("400,", "410,")
config["unit_weights"]["B"] = dict(baseline=0,alt=1)
job["exposure_files"][0] = job["exposure_files"][0].replace(".00076",".00081")
assert solve(**job)["pass_count"] == [0,1]
