"""Installed continuous deposition domains and independent optical checks."""
from math import pi, sin
from os_photonics import solve
from os_photonics.study import record, replay
from os_photonics.lot_receiver import _powers

job = solve(dict(task="guide",model="processcover"))["example"]
fit, target, probe = job["rows"]
job["rows"] += [dict(probe,id="costly",cost=5),dict(probe,id="held",role="holdout",value=.1)]
raw = solve(job)["result"]
assert raw["initial"]["holdouts"] == [dict(id="held",overlap=False)]
assert raw["initial"]["pass_count"] == [0,1]
assert raw["initial"]["plan"]["selected"] == ["new"]
assert raw["initial"]["plan"]["status"] == "separated"

def airy(d,w):
    f = sin(4*pi*d/w)**2
    return 9*f/(16+9*f)

for i in range(1350,3151):
    d = i/10
    if airy(d,600) <= .001:
        assert any(b["box"][1][0] <= d-225 <= b["box"][1][1] and
                   b["ranges"][1][0] <= airy(d,400) <= b["ranges"][1][1] for b in raw["boxes"])
job["rows"].append(dict(probe,id="confirm",role="verify",value=.36))
saved = record(job,source="synthetic")
assert replay(saved,atol=0,rtol=0)["matches"]
result = saved["result"]
assert result["initial"] == raw["initial"]
assert result["conditioned"]["decision"] == "pass"
job["rows"][-1]["value"] = 0
assert solve(job)["result"]["conditioned"]["decision"] == "fail"
job["rows"].append(dict(probe,id="conflict",role="verify",value=.36))
assert solve(job)["result"]["conditioned"]["status"] == "excluded"
coarse = solve(dict(job,max_boxes=1))["result"]
assert coarse["budget"] and coarse["conditioned"]["decision"] == "unresolved"

# Two units and a witness share one additive layer drift and the scale.
job.update(rows=[fit,target],scale_range=[.999,1.001])
stack = dict(substrate_n=1.5,layers=[dict(n=2,thickness_nm=150,bounds_nm=[50,250]),
                                     dict(n=1.4,thickness_nm=105,bounds_nm=[90,120])])
job["stacks"].append(dict(id="second",unit="B",stack=stack,axes=[0,None]))
rays = [dict(wavelength_nm=w,angle_deg=a,polarization=p,weight=g)
        for w,a,p,g in [(532,45,"p",1),(700,30,"s",3)]]
job["rows"].append(dict(target,id="transmit",device="second",quantity="T",samples=rays,limits=[.6,1]))
job["min_pass"] = 2
out = solve(job)["result"]
assert out["initial"]["pass_count"] == [1,2]
for b in out["boxes"]:
    for f in b["box"][0]:
        for u in b["box"][1]:
            layers = [(layer["thickness_nm"]*f+shift,[(400,layer["n"]),(800,layer["n"])])
                      for layer,shift in zip(stack["layers"],(u,0))]
            power = sum(_powers(stack,layers,r,r["polarization"])["T"]*r["weight"]/4 for r in rays)
            assert b["ranges"][2][0] <= power <= b["ranges"][2][1]
print(out["initial"],out["visited"])
