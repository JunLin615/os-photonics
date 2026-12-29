"""Select a synthetic finite slit before generating the follow-up datum."""
import cmath
import json
import math
from os_photonics import solve


def power(w):
    n = 2+.03j
    p = cmath.exp(2j*math.pi*110*n/w)
    r = (1-n)/(1+n)
    return dict(R=abs(r*(1-p*p)/(1-r*r*p*p))**2,
                T=abs((1-r*r)*p/(1-r*r*p*p))**2)


def row(key, wavelengths, quantity="T", error=.005):
    samples = [dict(weight=1, angle_deg=0, polarization="s", wavelength_nm=w)
               for w in wavelengths]
    return dict(id=key, stage=1, specimen="witness", samples=samples, quantity=quantity,
                abs_error=error, split="probe")


def read(setting, split="fit"):
    values = [power(s["wavelength_nm"])[setting["quantity"]] for s in setting["samples"]]
    return dict(setting, value=sum(values)/len(values), split=split)


fit = [read(row(key,[600],key,.001)) for key in "RT"]
probes = [row(str(w),[w-2,w,w+2]) for w in (450,500,530,550,600,620,650,700)]
case = dict(task="growthcover", method="taylor", source="synthetic", kind="synthetic",
            instrument="equal three-line slit", witness=dict(substrate_n=1),
            layers=[dict(n=2,range_nm=[20,190])], extinction=dict(stage=1,range=[0,.1],resolution=.0002),
            max_boxes=8192, resolution_nm=.125)


def choose(settings):
    return solve(dict(case, observations=fit+settings, plan=dict(stage=1,count=1)))["result"]["design"]


plan = choose(probes)
assert plan["selected"] == ["700"] and .10 < plan["margin"] < .101
assert choose([dict(p,abs_error=.06) for p in probes])["status"] == "inconclusive"
chosen = next(p for p in probes if p["id"] == plan["selected"][0])
new = read(chosen)
check = read(row("hold",[530],error=.001),"holdout")
result = solve(dict(case, observations=fit+[new,check]))["result"]
ranges = [b["range_nm"][0] for b in result["boxes"]]
assert ranges and all(109 < a <= b < 111 for a,b in ranges)
assert not result["predictions"][0]["excluded"]
print(json.dumps(dict(probe_nm=chosen["id"],margin=plan["margin"],observed=new["value"],
                      thickness_nm=[min(a for a,b in ranges),max(b for a,b in ranges)],
                      holdout=result["predictions"])))
