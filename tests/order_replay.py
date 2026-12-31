"""Installed batch replay with a hidden Node, strict CSV and a preflight cap."""
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
from copy import deepcopy
import json
import os
import subprocess
import sys
from os_photonics import order_process as process

data = run_path(str(Path(__file__).with_name("order_disk.py")))
report,job,frozen = (data[k] for k in ("report","job","out"))
saved = json.dumps(frozen,allow_nan=False)
sensor = job["detector"]
cal = dict(positive=sensor["positive"],negative=sensor["negative"],
           calibrations=[line["calibration"] for line in sensor["lines"]])
other = deepcopy(cal)
other["calibrations"][0]["R"][0]["A_per_absorbed_W"] = 0
errors = dict(source="synthetic box",kind="synthetic",positive_A=1e-21,negative_A=1e-21,
              lines=[dict(wavelength_nm=600,**{k:[dict(center_nm=[0,0,70],A_per_absorbed_W=0)]
                                              for k in "RT"})])
csv = "batch,design,scenario,reading,observed_A,tolerance_A,kind,source\n"
for name in ("normal","blocked","uncertain"):
    csv += f'{name},glass,nominal,difference_A,{data["expected"]},9e-22,independent_numerical,"TE, TM"\n'
request = dict(batches=dict(normal=cal,blocked=other,missing=cal,uncertain=dict(cal,errors=errors)),
               holdouts_csv=csv,required=job["required"])
with TemporaryDirectory() as tmp:
    target = Path(tmp)/"archive.json"
    def run(operation,options):
        return json.loads(subprocess.check_output(
            [sys.executable,"-BI","-m","os_photonics.order_process",operation,str(target)],
            env=dict(os.environ,PATH=tmp),input=json.dumps(options),text=True))
    target.write_text(json.dumps(report))
    expected = dict(weyl_solves=144,linear_solves=8,worker_sessions=2,unknowns=6)
    assert run("estimate",dict(quadrature=job["quadrature"],detector=sensor))==expected==frozen["estimate"]
    assert run("arrays",dict(job,max_weyl_solves=143))["status"]=="unresolved"
    target.write_text(saved)
    responses = run("replay",request)["results"]
    print({name:row["designs"]["glass"]["status"] for name,row in responses.items()})
    assert responses["normal"]["accepted"]==["glass"]
    assert responses["blocked"]["designs"]["glass"]["status"]=="fail"
    assert responses["missing"]["designs"]["glass"]["status"]=="unresolved"
    assert responses["uncertain"]["designs"]["glass"]["status"]=="unresolved"
    def read(name):
        return responses[name]["designs"]["glass"]["scenarios"]["nominal"]["readout"]
    assert read("normal")["readings"]==data["r"]["readings"]
    assert read("normal")["shifts_A"]==data["r"]["shifts_A"]
    assert read("blocked")["readings"]["positive_A"]==1e-20
    assert len(read("uncertain")["shifts_A"]["radial"]["readings"]["positive_A"])==3
for malformed in [csv.replace("glass","unregistered"),csv.replace("9e-22","nan"),csv.replace(",kind",",source")]:
    try:
        process.replay(frozen,**dict(request,holdouts_csv=malformed))
    except ValueError:
        pass
    else:
        raise AssertionError("unregistered or malformed evidence")
assert saved==json.dumps(frozen,allow_nan=False)

# Raw currents are from isolated reference cells, not the glass holdout.
current = "positive_A,positive_A_error,negative_A,negative_A_error\n"
headers = ("wavelength_nm,side,x_nm,y_nm,distance_nm,absorbed_W,absorbed_W_error,"
           "A_per_absorbed_W,A_per_absorbed_W_error,"+current)
standards = ("600,T,0,0,70,1e-18,0,.4,0,1e-20,0,4.2e-19,0\n"
             "600,R,0,0,70,1e-18,0,.5,0,4.1e-19,1e-20,7e-20,0\n"
             "600,R,0,0,70,2e-18,0,.5,0,8.1e-19,0,1.2e-19,0\n")
refs = dict(dark_csv=current+"1e-20,0,2e-20,0\n",cells_csv=headers+standards,
            source="isolated synthetic standards",kind="synthetic",positive_limit_A=1e-18,negative_limit_A=1e-18)
calibrated = process.reference(frozen,**refs)
assert calibrated["status"]=="computed"
fractions = calibrated["batch"]["calibrations"][0]["R"][0]["collection"]
assert max(abs(x-y) for x,y in zip(fractions,[.8,.1]))<1e-14
request["batches"]["normal"] = calibrated["batch"]
assert process.replay(frozen,**request)["results"]["normal"]["accepted"]==["glass"]
for rows,reason in [(headers,"missing_reference"),
                    (headers+standards.replace("8.1e-19","6.1e-19"),"inconsistent_or_nonpassive_collection"),
                    (headers+standards.replace("4.2e-19","2e-18"),"possible_reference_overload")]:
    out = process.reference(frozen,**dict(refs,cells_csv=rows))
    assert out["reason"]==reason and "batch" not in out
loose = standards.replace(".5,0,", ".5,.01,").replace("1e-18,0,", "1e-18,1e-20,")
wide = process.reference(frozen,**dict(refs,cells_csv=headers+loose))
assert wide["batch"]["errors"]["lines"][0]["R"][0]["collection"][0]>0
request["batches"]["normal"] = wide["batch"]
assert process.replay(frozen,**request)["results"]["normal"]["designs"]["glass"]["status"]=="unresolved"
