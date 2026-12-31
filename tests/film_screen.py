"""Synthetic current records in mA, analytical quarter-wave and half-wave."""
import json
import subprocess
import sys
from os_photonics import workflow, film_screen, study

fit = []
for k, (s,p) in enumerate([(0,0),(1,0),(0,1),(1,1),(1,1j)]):
    ray = dict(wavelength_nm=600, angle_deg=0, sp_sqrt_W=[[s,0],[p.real,p.imag]])
    fit.append(dict(id=str(k), split="fit", kind="synthetic", sigma_A=1e-6,
                    rays=[ray], current_A=abs(p)**2+s*s))
cal = dict(wavelengths_nm=[600], angles_deg=[0], source="synthetic unit",
           observations=fit, port="transmission")
csv = dict(columns=dict(id="sample", split="use", current="m", tolerance="e", setup="path"),
           text="sample,use,path,m,e\nw,witness,test,640,1\np,product,part,1000,1",
           source="synthetic Airy", kind="synthetic", unit="mA")
def beam(d):
    layer = dict(group="run", n_u=2, n_v=2, n_z=2, thickness_nm=d)
    return [dict(layers=[layer], incident=[[1,0],[0,0],[0,0],[0,0]],
                 wavelength_nm=600, angle_deg=0)]
args = dict(model={"$result":["model"]}, observations={"$result":["rows"]},
            setups=dict(test=beam(75), part=beam([149.999,150.001]), signal=beam(150)),
            requirements=dict(signal=[.99,1.01]), sigma_margin=2,
            candidates=dict(a=dict(run={}), b=dict(run=dict(scale=2))))
job = dict(steps=[dict(id="model", call="film_instrument.calibrate", arguments=cal),
                  dict(id="rows", call="film_screen.records", arguments=csv),
                  dict(id="check", call="film_screen.screen", arguments=args)])
response = json.loads(subprocess.check_output([sys.executable,"-I","-m","os_photonics.workflow"],
                                             input=json.dumps(job).encode()))["results"]
# Original single box and tolerance remain unresolved after #2549 (see #1990).
assert response["check"]["status"] == "unvalidated"
assert response["check"]["reports"]["a"]["product"]["p"] == "overlap"
args["setups"]["part"] = dict(regions=[beam([149.999,150]), beam([150,150.001])])
response = workflow.solve(**job)["results"]
assert response["check"]["status"] == "pass"
assert response["check"]["reports"]["b"]["witness"] == "excluded"
saved = study.record(dict(utility="workflow", arguments=job), source="synthetic")
assert study.replay(saved, atol=0, rtol=0)["matches"]
print(response["check"]["reports"]["a"]["predictions"]["part"]["current_range_A"])
args.update(model=response["model"], observations=response["rows"])
def check():
    return film_screen.screen(**args)
args["requirements"]["signal"] = [0,.5]
assert check()["status"] == "fail"
args["observations"][1]["current_A"] = 0
assert check()["status"] == "validation_failed"
args["observations"][1]["current_A"] = None
assert check()["status"] == "unvalidated"
args["observations"][1]["current_A"] = 1
args["setups"]["signal"][0]["wavelength_nm"] = 610
assert check()["current_hulls_A"]["signal"] is None and check()["status"] == "unresolved"
args["observations"][0]["current_A"] = .3
assert check()["status"] == "inconsistent"
args["observations"][0]["current_A"] = None
assert check()["status"] == "unresolved"
assert len([r for r in check()["reports"].values() if r["system"]]) == 2
