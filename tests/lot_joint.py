"""One response per calibrated row across independent exposures."""
from fractions import Fraction
from os_photonics.coating_manifest import solve
from os_photonics.study import record, replay
from os_photonics.utilities import guide

job = guide("coating_manifest")["example"]
job["manifest"] = "unit,spectrum\nA,a1\nB,b1\n"
a = job["spectra"]["a1"]
job["spectra"]["b1"] = dict(a, text=a["text"].replace(",36,", ",35,"))
meter = job["protocol"]["detector_files"]["pump"]
header = "wavelength_nm,angle_deg,polarization,reference_W,raw_A,abs_error_A,abs_error_W\n"
meter["text"] = header + "400,0,s,.001,.001,.0001,0\n"
job["response_shapes"] = {"alt": dict(pump=dict(meter,text=header+"400,0,s,.001,.0011,.0001,0\n"))}
job["continuous"] = dict(source="synthetic", drift_A=[0,0])
job["exposure_files"][0] += "B,pump,B,synthetic,false,.0007,.00001\n"
assert solve(**job)["pass_count"] == [0,2]
job["continuous"]["shared_rows"] = True
saved = record(dict(utility="coating_manifest",arguments=job), source="synthetic")
assert replay(saved, atol=0, rtol=0)["matches"]
assert saved["result"]["pass_count"] == [0,1]
assert [u["status"] for u in saved["result"]["units"]] == ["unresolved"]*2
job["continuous"]["references"] = {"pump":dict(meter,text=header+"400,0,s,.001,.001,.000001,0\n")}
r = solve(**job)
assert r["pass_count"] == [1,1]
assert [u["status"] for u in r["units"]] == ["pass","fail"]
job["continuous"]["references"]["pump"]["text"] = header+"400,0,s,.001,.0014,.000001,0\n"
r = solve(**job)
assert r["continuous"]["references"]["status"] == "inconsistent"
assert r["pass_count"] == [0,2]

# A two-dimensional simplex. Two separate wavelengths require interior weights.
files = job["protocol"]["detector_files"]
def shape(p, s):
    spec = dict(meter, text=header+f"400,0,s,.001,{p},0,0\n1200,0,s,.001,{s},0,0\n")
    return dict(pump=spec, signal=spec)
files.update(shape(.001,.001))
job["response_shapes"] = dict(blue=shape(.0015,.001), red=shape(.001,.0015))
job["exposure_files"][0] = job["exposure_files"][0].splitlines()[0] + """
A,pump,A,synthetic,false,.00072,.000001
A,signal,A,synthetic,false,.00080,.000001
B,pump,B,synthetic,false,.00072,.000001
B,signal,B,synthetic,false,.00080,.000001
"""
job["continuous"].pop("references")
r = solve(**job)
assert r["pass_count"] == [0,2]
w = r["continuous"]["maximum_at"]["weights"]
assert all(abs(Fraction(w[k])-v) < .004 for k,v in dict(blue=.25,red=.5,baseline=.25).items())
job["continuous"]["references"] = dict(pump=dict(meter, text=header+
    "400,0,s,.001,.001125,.0000001,0\n1200,0,s,.001,.00125,.0000001,0\n"))
assert solve(**job)["pass_count"] == [2,2]
# Fixed calibration with common rows also supports a single file.
job.pop("response_shapes")
job["continuous"].pop("references")
assert solve(**job)["pass_count"] == [0,0]
