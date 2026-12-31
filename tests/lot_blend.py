"""Two unknown calibration parameters, both shared across detector bands and parts."""
from os_photonics.coating_manifest import solve, supplement
from os_photonics.lot_report import export_csv
from os_photonics.study import record, replay
from os_photonics.utilities import guide

job = guide("coating_manifest")["example"]
job["manifest"] = "unit,spectrum\nA,a1\nB,b1\n"
a = job["spectra"]["a1"]
job["spectra"]["b1"] = dict(a, text=a["text"].replace(",36,", ",35,"))
files = job["protocol"]["detector_files"]
meter = files["pump"]
meter["text"] += "1200,0,s,.001,.001\n"
files["signal"] = meter
shifted = dict(meter, source="synthetic tilt", text=meter["text"].splitlines()[0]+
               "\n400,0,s,.001,.00125\n1200,0,s,.001,.00075\n")
job["response_shapes"] = {"tilt": dict(pump=shifted, signal=shifted)}
job["required_holdouts"] = ["pump", "signal"]
# A requires t=.5 and dark drift 40 uA. B requires t=.5 and drift 80 uA.
job["exposure_files"][0] = job["exposure_files"][0].splitlines()[0] + """
A,pump,A,synthetic,false,.00076,.000001
A,signal,A,synthetic,false,.00060,.000001
B,pump,B,synthetic,false,.00080,.000001
B,signal,B,synthetic,false,.00064,.000001
"""
assert solve(**job)["pass_count"] == [0,0]
job["continuous"] = dict(source="synthetic", drift_A=[0,.0001])
saved = record(dict(utility="coating_manifest", arguments=job), source="synthetic")
report = saved["result"]
assert report["pass_count"] == [0,1]
assert all(u["status"] == "unresolved" for u in report["units"])
assert "maximum_at" in export_csv(saved)
assert replay(saved, atol=0, rtol=0)["matches"]
assert supplement(saved)["arguments"] == job
job["exposure_files"][0] = job["exposure_files"][0].replace(".00080",".00076").replace(".00064",".00060")
assert solve(**job)["pass_count"] == [0,2]
