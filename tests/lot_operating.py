"""Independent arithmetic check of the shared exposure CSV view."""
from math import isclose
from os_photonics.lot_report import rows, export_csv
from os_photonics.study import record
from os_photonics.utilities import guide

job = guide("coating_manifest")["example"]
job["manifest"] = "unit,spectrum\nA,a1\nB,b1\n"
a = job["spectra"]["a1"]
job["spectra"]["b1"] = dict(a, text=a["text"].replace(",36,", ",35,"))
meter = job["protocol"]["detector_files"]["pump"]
header = "wavelength_nm,angle_deg,polarization,reference_W,raw_A,abs_error_A,abs_error_W\n"
meter["text"] = header + "400,0,s,.001,.001,.0001,0\n"
job["continuous"] = dict(source="synthetic", drift_A=[.00001,.00001], shared_rows=True)
job["exposure_files"][0] += "B,pump,B,synthetic,false,.0007,.00001\n"
request = dict(utility="coating_manifest",arguments=job)
saved = record(request, source="synthetic")
r = list(rows(saved, view="operating"))
assert [row["count"] for row in r] == [0,0,1,1]
for i in (0,2):
    assert r[i]["predicted_raw_A"] == r[i+1]["predicted_raw_A"]
    assert sum(row["detector_status"]=="pass" for row in r[i:i+2]) == r[i]["count"]
    for row in r[i:i+2]:
        assert isclose(row["predicted_raw_A"], row["signal_A"]+.00001)
        assert isclose(row["residual_A"], row["predicted_raw_A"]-row["observed_A"],abs_tol=1e-18)
assert "maximum_at" in export_csv(saved,view="operating")
job["response_shapes"] = {"gap":dict(pump=dict(meter,text=meter["text"].replace("400,","410,")))}
other = record(request,source="synthetic")
for row in rows(other, view="operating"):
    assert row["detector_status"] == "unresolved" and row["predicted_raw_A"] is None
    assert isclose(row["missing_W"],.00064)
