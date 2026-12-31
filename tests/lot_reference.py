"""Use independent calibrated power exposures without tuning to the finished parts."""
from math import isclose
from os_photonics.coating_manifest import solve
from os_photonics.detector_csv import transfer_gain
from os_photonics.lot_report import rows
from os_photonics.study import record, replay
from os_photonics.utilities import guide

job = guide("coating_manifest")["example"]
files = job["protocol"]["detector_files"]
meter = files["pump"]
meter["text"] += "800,0,p,.002,.001\n"
header = "wavelength_nm,angle_deg,polarization,reference_W,raw_A,abs_error_A,abs_error_W\n"
first = "400,0,s,.001,.001,.00001,0\n"
second = "800,0,p,.002,.001,.000005,0\n"
reference = dict(meter, source="synthetic reference check", text=header+first+second)
job["references"] = dict(pump=reference)
request = dict(utility="coating_manifest", arguments=job)
saved = record(request, source="synthetic")
assert replay(saved, atol=0, rtol=0)["matches"]
result = saved["result"]
assert all(isclose(x,y) for x,y in zip(result["shared_gain"]["interval"], [.995,1.005]))
assert result["pass_count"] == [1,2]
assert result["transfer"]["status"] == "bounded"
reference["text"] = header + first + second.replace(".001,", ".0013,")
bad = record(request, source="synthetic")
assert bad["result"]["transfer"]["status"] == "inconsistent"
assert bad["result"]["status"] == "unresolved" and bad["result"]["pass_count"] == [0,3]
assert next(rows(bad, view="currents"))["predicted_low_A"] is None
reference["text"] = header + first + second.replace("800,", "900,")
gap = solve(**job)["transfer"]
assert gap["status"] == "unresolved" and gap["gaps"][0]["reason"] == "missing_nominal"
try:
    transfer_gain(files, files)
except ValueError:
    pass
else:
    raise AssertionError("self calibration accepted")
