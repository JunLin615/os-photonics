"""Do not select a different responsivity curve per band or finished part."""
from os_photonics.coating_manifest import solve, supplement
from os_photonics.lot_report import rows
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
shifted = dict(meter, source="synthetic sloped response", text=meter["text"].splitlines()[0]+
               "\n400,0,s,.001,.00125\n1200,0,s,.001,.00075\n")
job["response_shapes"] = {"tilt": dict(pump=shifted, signal=shifted)}
job["required_holdouts"] = ["pump", "signal"]
job["exposure_files"][0] += ("A,signal,ref A,synthetic,false,.00064,.00001\n"
                             "B,pump,meter B,synthetic,false,.0008,.00001\n"
                             "B,signal,ref B,synthetic,false,.00048,.00001\n")
job["shared_gain"] = dict(source="synthetic", interval=[.99,1.01])
saved = record(dict(utility="coating_manifest", arguments=job), source="synthetic")
assert replay(saved, atol=0, rtol=0)["matches"]
r = saved["result"]
assert [x["status"] for x in r["units"]] == ["unresolved"]*2
assert r["status"] == "fail" and r["pass_count"] == [1,1]
assert [x["status"] for x in rows(saved)] == ["pass","fail","fail","pass"]
assert len(list(rows(saved, view="currents"))) == 8
assert supplement(saved)["arguments"] == job
assert solve(**dict(job, min_pass=1))["status"] == "pass"
