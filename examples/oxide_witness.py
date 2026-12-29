"""Published n,k with synthetic scale perturbation, matched external media."""
import cmath
import json
import math
from pathlib import Path
from os_photonics import solve

medium = json.loads(Path(__file__).with_name("oxide_indices.json").read_text(encoding="utf8"))["media"][0]
table = dict(source=medium["source"], samples=[[1000*w,n,k] for w,n,k in medium["rows_um"]])


def film_index(w, scale):
    u = w / 1000
    rows = medium["rows_um"]
    for (a,n,k),(b,m,h) in zip(rows,rows[1:]):
        if a <= u <= b:
            t = (u-a)/(b-a)
            return complex(n+t*(m-n),scale*(k+t*(h-k)))
    raise ValueError("outside index table")


def simulate(w, key, scale=1.25):
    z = film_index(w, scale)
    p = cmath.exp(2j*math.pi*110*z/w)
    r = (1-z)/(1+z)
    amplitude = (1-r*r)*p if key == "T" else r*(1-p*p)
    return abs(amplitude/(1-r*r*p*p))**2


def channel(w, split, key="T", slit=True):
    waves = [w-2,w,w+2] if slit else [w]
    row = dict(id=key+str(w)+('-slit' if slit else '-line'), stage=1, specimen="witness", split=split, quantity=key,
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
assert plan["selected"] == ["T700-slit"] and len(plan["groups"]) == 3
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

# A different explanation for the very same readings.
for row in rows:
    power = sum(simulate(s["wavelength_nm"],row["quantity"],1) for s in row["samples"])/len(row["samples"])
    assert abs(.996*power-row["value"]) < row["abs_error"]
settings = dict(base,resolution_nm=.01,observations=[dict(r,apply_gain=True) for r in rows])
loose,tight = [s["result"] for s in solve([dict(settings,gain_range=b)
                                           for b in ([.97,1.03],[.999,1.001])])]
assert any(b["range_nm"][0][0]<=110<=b["range_nm"][0][1] and
           b["gain_range"][0]<=.996<=b["gain_range"][1] for b in loose["boxes"])
assert not loose["predictions"][0]["excluded"]
assert tight["status"] == "excluded"
print(json.dumps(dict(alternate_gain=.996,boxes=len(loose["boxes"]),tight=tight["status"],
                      alternate_holdout=loose["predictions"])))


def absorption(scale, pol, d):
    # Propagate a unit tangential output backwards through the single film.
    def basis(n):
        q = cmath.sqrt(n*n-.5)
        return q, q if pol == "s" else n*n/q

    y0, ys = basis(1)[1], basis(1.52)[1]
    q, y = basis(film_index(532,scale))
    delta = math.tau*d*q/532
    c, s = cmath.cos(delta), -1j*cmath.sin(delta)
    e, h = c+s*ys/y, c*ys+s*y
    t = 2*y0/(e*y0+h)
    r = t*e-1
    return 1-abs(r)**2-abs(t)**2*ys.real/y0.real


probes = [dict(id=pol,stage=1,specimen="product",quantity="A",split="probe",
               samples=[dict(weight=1,wavelength_nm=532,angle_deg=45,polarization=pol)]) for pol in "sp"]
for case,scale in [(settings,1),(dict(trial,observations=rows),1.25)]:
    query = dict(case,observations=case["observations"]+probes,
                 product=dict(substrate_n=1.52,scale_range=[.99,1.01]))
    if scale == 1:
        query["gain_range"] = [.97,1.03]
    pred = solve(query)["result"]["predictions"][1:]
    for p in pred:
        lo, hi = p["range"]
        pol = p["id"]
        assert all(lo<=absorption(scale,pol,d)<=hi for d in (108.9,110,111.1))
        if pol == "s":
            assert (absorption(scale,pol,110) < .03) == (scale == 1)
            assert (hi < .03) == (scale == 1)
    # 1 mW incident, unknown s/p power split, isotropic film.
    print(json.dumps(dict(k_multiplier=scale,nominal_s_uW=1000*absorption(scale,"s",110),
                          unknown_pol_uW=[1000*min(p["range"][0] for p in pred),
                                          1000*max(p["range"][1] for p in pred)])))


# Both gain and k unknown. Add a pair of independently synthesized readings.
more = [channel(500,"fit",key,False) for key in "TR"]
joint = dict(trial,resolution_nm=.06,gain_range=[.97,1.03],
             observations=[dict(r,apply_gain=True) for r in more+rows]+probes)
bounds = []
for parts in (1,4,8):
    product = dict(substrate_n=1.52,scale_range=[.99,1.01],scale_parts=parts)
    result = solve(dict(joint,product=product))["result"]
    assert result["status"] != "budget" and not result["predictions"][0]["excluded"]
    assert any(b["range_nm"][0][0]<=110<=b["range_nm"][0][1] and
               b["k_scale_range"][0]<=1.25<=b["k_scale_range"][1] and
               b["gain_range"][0]<=1<=b["gain_range"][1] for b in result["boxes"])
    pred = result["predictions"][1:]
    for p in pred:
        lo, hi = p["range"]
        assert all(lo<=absorption(1.25,p["id"],110*(.99+.02*i/parts))<=hi for i in range(parts+1))
    bounds.append([1000*min(p["range"][0] for p in pred),1000*max(p["range"][1] for p in pred)])
assert bounds[0][0] < 30 < bounds[1][0] < bounds[2][0]
print(json.dumps(dict(joint_unknown_pol_uW=bounds)))
