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


# Same wavelength, compare ideal coherent ports at a fixed substrate plane.
def port(i, fixed=True):
    n = 2+.03j
    p = cmath.exp(2j*math.pi*110*n/600)
    r = (1-n)/(1+n)
    reflected = r*(1-p*p)/(1-r*r*p*p)
    if fixed:
        reflected *= cmath.exp(-4j*math.pi*110/600)
    return abs(reflected+1j**i)**2/4


steps = [dict(row("phase"+str(i),[600],"fringe"),reference_plane="substrate",phase_rad=i*math.pi/2)
         for i in range(4)]
assert choose(steps)["status"] == "inconclusive"
two = solve(dict(case,observations=fit+steps,plan=dict(stage=1,count=2)))["result"]["design"]
assert two["selected"] == ["phase1","phase2"] and two["margin"] > .053
for fixed in (True,False):
    frames = [dict(steps[i],split="fit",value=port(i,fixed)) for i in (1,2)]
    result = solve(dict(case,observations=fit+frames+[check]))["result"]
    if fixed:
        assert result["boxes"] and all(109<b["range_nm"][0][0]<=b["range_nm"][0][1]<111
                                       for b in result["boxes"])
        assert not result["predictions"][0]["excluded"]
    else:
        assert result["status"] == "excluded"
    print(json.dumps(dict(substrate_reference=fixed,ports=[f["value"] for f in frames],
                          status=result["status"],margin=two["margin"])))


# A rectangular exposure integrates the reference arm, without reducing
# either arm's own intensity. All motion values are synthetic.
for h in (75,150):
    motion = dict(history_s_nm=[[0,-h],[.5,h],[1,-h]], source="synthetic",
                  clock="common",frame="normal vacuum reference",positive="away",
                  window_s=[0,1],interpolation="linear")
    swept = [dict(s,reference_motion=motion) for s in steps]
    two = solve(dict(case,observations=fit+swept,plan=dict(stage=1,count=2)))["result"]["design"]
    assert (two["status"] == "separated") == (h==75)
    dc = (1+power(600)["R"])/4
    limit = 4*math.pi*h/600
    contrast = math.sin(limit)/limit
    frames = [dict(swept[i],split="fit",value=dc+contrast*(port(i)-dc)) for i in (1,2)]
    fit_result = solve(dict(case,observations=fit+frames))["result"]
    assert fit_result["boxes"]
    assert any(b["range_nm"][0][0]<50 for b in fit_result["boxes"]) == (h==150)
    print(json.dumps(dict(reference_peak_nm=h,margin=two["margin"],dc=dc)))

# Restore a nonzero phasor at the full-cycle null with a common gate.
motion["gate"] = dict(source="synthetic",interpolation="linear",transmission=[0,1,0])
steps = [dict(s,reference_motion=motion) for s in steps]
pair = solve(dict(case,observations=fit+steps,plan=dict(stage=1,count=2)))["result"]["design"]
assert pair["status"] == "separated" and .009 < pair["margin"] < .010
print(json.dumps(dict(gated_phases=pair["selected"],gap=pair["margin"])))
