"""Independent lossy Airy sums and absolute response over process boxes."""
from cmath import exp, sqrt
from itertools import product
from math import pi, radians, sin
from os_photonics import solve
from os_photonics.process_receiver import solve as receive


def airy(ray,z):
    # Sum forward and backward round trips directly for one oblique film.
    w = ray["wavelength_nm"]
    x = sin(radians(ray["angle_deg"]))
    n = (2+.005*z)+1j*((.05 if w==532 else .04)+.025*z)
    q = sqrt(n*n-x*x)
    a,b,c = (sqrt(1-x*x),q,sqrt(1.5**2-x*x))
    if ray["polarization"]=="p":
        a,b,c = 1/a,n*n/b,1.5**2/c
    f,g = (a-b)/(a+b),(b-c)/(b+c)
    h = exp(2j*pi*90*q/w)
    t = (1+f)*(1+g)*h/(1+f*g*h*h)
    r = (f+g*h*h)/(1+f*g*h*h)
    return abs(r)**2,abs(t)**2*c.real/a.real


s = dict(wavelength_nm=532,angle_deg=20,polarization="s",weight=1)
p = dict(wavelength_nm=800,angle_deg=45,polarization="p",weight=2)
def signal(z,u):
    return (.5*(1+.2*u)*airy(s,z)[1]+2*.8*(1-.1*u)*airy(p,z)[1])/3


meter = dict(id="raw",source="synthetic",gain_counts=[900,1100],dark_counts=[0,30],
             references=[dict(power=p,counts=20+p*1000,error_counts=.2) for p in (0,1)])
fit = dict(id="raw",device="part",role="fit",quantity="T",response_axis="tilt",response_mode="absolute",
           samples=[dict(s,efficiency=.5,relative_response=.2),dict(p,efficiency=.8,relative_response=-.1)],
           instrument="raw",counts=20+1000*signal(.5,.25),error_counts=9)
verify = dict(id="extra",device="part",role="verify",quantity="T",response_mode="absolute",
              samples=[dict(s,efficiency=.55)],instrument="raw",
              counts=20+1000*.55*airy(s,.5)[1],error_counts=5)
target = dict(id="heat",device="part",role="target",quantity="A",limits=[0,.15],samples=[s])
layer = dict(thickness_nm=90,bounds_nm=[85,95],n=dict(source="synthetic",samples=[[532,2,.05],[800,2,.04]]))
part = dict(id="part",unit="piece",axes=[None],method="taylor",stack=dict(substrate_n=1.5,layers=[layer]),
            index_errors=[dict(axis="material",delta_n=.005,delta_k=.025)])
axes = [dict(id=k,source="synthetic",resolution=d) for k,d in (("material",.03125),("tilt",.25))]
job = dict(task="processcover",source="synthetic",kind="synthetic",min_pass=1,
           layer_radius_nm=[],resolution_nm=1,max_boxes=1023,error_axes=axes,
           stacks=[part],instruments=[meter],rows=[fit,verify,target,dict(verify,role="holdout",id="blind",counts=0)])
report = solve(job)["result"]
assert not report["budget"] and not report["initial"]["holdouts"][0]["overlap"]
for b in report["boxes"]:
    for z,u in product(*([l,(l+h)/2,h] for l,h in b["box"][1:])):
        values = signal(z,u), .55*airy(s,z)[1], 1-sum(airy(s,z))
        assert all(l<=v<=h for (l,h),v in zip(b["ranges"],values))
for use in (False,True):
    out = receive(job=job,incident_W={"heat":.001},conditioned=use)
    band = out["bands"]["heat"]
    print(out["process_summary"]["retained"],band["outer_W"],band["sampled_W"])
    assert out["max_outside_fraction"] == 0 and out["feasible_samples"]
    for key in ("minimum_sample","maximum_sample"):
        point = band[key]
        _,z,u = point["process"]
        assert abs(point["fractions"]["raw"]-signal(z,u))<1e-14
    if not use:
        initial = band["outer_W"]
    else:
        assert band["outer_W"][0]>initial[0] and band["outer_W"][1]<=initial[1]
for change in (dict(stacks=[dict(part,method="reflection")]),
               dict(stacks=[dict(part,index_errors=[dict(axis="material",delta_k=.06)])]),
               dict(rows=[fit,verify,dict(target,response_mode="absolute",samples=[dict(s,efficiency=.8)])]),
               dict(rows=[dict(fit,samples=[dict(s,efficiency=.9,relative_response=.2)]),target])):
    try:
        solve(dict(job,**change))
    except ValueError:
        continue
    raise AssertionError(change)

# For a transparent matched film absolute transmitted power is efficiency,
# not one minus measured reflection.
bare = dict(part,method="reflection",stack=dict(substrate_n=1,layers=[dict(layer,n=1)]),index_errors=[None])
fixed = dict(job,stacks=[bare],error_axes=[],rows=[dict(verify,role="fit",counts=570),
                                                  dict(target,quantity="T",limits=[.99,1])])
box, = solve(fixed)["result"]["boxes"]
assert box["ranges"][0][0]<=.55<=box["ranges"][0][1] and box["grade"]=="pass"
