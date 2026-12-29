"""Published n,k with synthetic scale perturbation, matched external media."""
import cmath
import json
import math
from pathlib import Path
from os_photonics import solve

medium = json.loads(Path(__file__).with_name("oxide_indices.json").read_text(encoding="utf8"))["media"][0]
table = dict(source=medium["source"], samples=[[1000*w,n,k] for w,n,k in medium["rows_um"]])


def simulate(w, key):
    u = w / 1000
    rows = medium["rows_um"]
    for (a,n,k),(b,m,h) in zip(rows,rows[1:]):
        if a <= u <= b:
            t = (u-a)/(b-a)
            z = complex(n+t*(m-n),1.25*(k+t*(h-k)))
            p = cmath.exp(2j*math.pi*110*z/w)
            r = (1-z)/(1+z)
            amplitude = (1-r*r)*p if key == "T" else r*(1-p*p)
            return abs(amplitude/(1-r*r*p*p))**2
    raise ValueError("outside index table")


def channel(w, split, key="T", slit=True):
    waves = [w-2,w,w+2] if slit else [w]
    row = dict(id=key+str(w), stage=1, specimen="witness", split=split, quantity=key,
               samples=[dict(weight=1, wavelength_nm=x, angle_deg=0, polarization="s") for x in waves],
               abs_error=.005 if slit else .001)
    if split != "probe":
        row["value"] = sum(simulate(x,key) for x in waves)/len(waves)
    return row


base = dict(task="growthcover", method="taylor", source=medium["source"]+" synthetic k multiplier",
            instrument="idealized", kind="synthetic", witness=dict(substrate_n=1),
            layers=[dict(n=table,range_nm=[20,190])], resolution_nm=.3, max_boxes=8192)
trial = dict(base,extinction=dict(stage=1,mode="scale",range=[.25,3],resolution=.025))
fit = [channel(600,"fit",key,False) for key in "RT"]
options = [channel(w,"probe") for w in (500,550,600,700)]
plan = solve(dict(trial,observations=fit+options,plan=dict(stage=1,count=1)))["result"]["design"]
assert plan["selected"] == ["T700"] and len(plan["groups"]) == 3
rows = fit + [channel(700,"fit"),channel(530,"holdout")]
fixed,variable = [s["result"] for s in solve([dict(q,observations=rows) for q in (base,trial)])]
assert fixed["status"] == "excluded"
pairs = [(b["range_nm"][0],b["k_scale_range"]) for b in variable["boxes"]]
assert any(a<=110<=b and l<=1.25<=h for (a,b),(l,h) in pairs)
assert all(109<a<=b<111 and 1<l<=h<1.5 for (a,b),(l,h) in pairs)
assert not variable["predictions"][0]["excluded"]
print(json.dumps(dict(selected=plan["selected"],gap=plan["margin"],fixed=fixed["status"],
                      scale=[min(x[0] for _,x in pairs),max(x[1] for _,x in pairs)],
                      holdout=variable["predictions"])))
