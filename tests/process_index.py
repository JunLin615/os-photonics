"""Synthetic two-color responsivity drift and deposited film-index error."""
from math import sin, pi
from itertools import product
from os_photonics import solve
from os_photonics.process_receiver import solve as receive, _point

layer = dict(n=dict(source="synthetic",samples=[[400,2.02,0],[800,1.98,0]]),
             thickness_nm=100,bounds_nm=[95,105])
stack = dict(substrate_n=1,layers=[layer])
witness = dict(id="coupon",stack=stack,axes=[0],index_errors=[dict(axis="film",delta_n=.04)])
meter = dict(id="diode",source="synthetic",gain_counts=[900,1100],dark_counts=[0,30],
             references=[dict(power=x,counts=10+1000*x,error_counts=.1) for x in (0,1)])
def ray(w):
    return dict(wavelength_nm=w,angle_deg=0,polarization="s",weight=1)

def airy(w,d,u):
    n = 2.06-.0001*w+.04*u
    a = ((n-1/n)/2*sin(2*pi*n*d/w))**2
    return a/(1+a)

def reading(d,u,z):
    return ((1+.5*z)*airy(400,d,u)+(1-.5*z)*airy(800,d,u))/2

fit = dict(id="raw",role="fit",device="coupon",quantity="R",instrument="diode",
           response_axis="tilt",counts=10+1000*reading(100,.5,-.5),error_counts=6,
           samples=[dict(ray(400),relative_response=.5),dict(ray(800),relative_response=-.5)])
verify = dict(id="extra",role="verify",device="part",quantity="R",instrument="diode",
              counts=10+1000*airy(800,100,.5),error_counts=4,samples=[ray(800)])
target = dict(id="signal",role="target",device="part",quantity="T",limits=[.61,.67],samples=[ray(800)])
job = dict(task="processcover",source="synthetic",kind="synthetic",min_pass=1,
           stacks=[witness,dict(witness,id="part",unit="A")],instruments=[meter],
           error_axes=[dict(id=k,source="synthetic",resolution=.125) for k in ("film","tilt")],
           layer_radius_nm=[1],resolution_nm=.5,max_boxes=4095,
           rows=[fit,verify,target,dict(fit,id="blind",role="holdout",counts=90)])
report = solve(job)["result"]
assert not report["budget"] and report["error_axes"] == job["error_axes"]
assert 0 < report["conditioned"]["retained"] < report["initial"]["retained"]
assert not report["initial"]["holdouts"][0]["overlap"]
for b in report["boxes"]:
    for _,dd,u,z in product(*b["box"]):
        r = airy(800,100+dd,u)
        for value,(l,h) in zip((reading(100+dd,u,z),r,1-r),b["ranges"]):
            assert l <= value <= h
for conditioned in (False,True):
    result = receive(job=job,incident_W={"signal":.001},conditioned=conditioned)
    assert result["max_outside_fraction"] == 0 and result["feasible_samples"]
    band = result["bands"]["signal"]
    for point in (band["minimum_sample"],band["maximum_sample"]):
        _,dd,u,z = point["process"]
        assert abs(point["fractions"]["raw"]-reading(100+dd,u,z)) < 1e-14
    print(result["process_summary"]["retained"],band["outer_W"],band["sampled_W"])

# A second film with opposite index slope. Oblique p crosses the
# admittance turning point near 1.22. Check all independent corners.
stack["layers"].append(dict(n=1.22,thickness_nm=90,bounds_nm=[90,90]))
for device in job["stacks"]:
    device.update(axes=[0,None],index_errors=witness["index_errors"][:1]+[dict(axis="film",delta_n=-.03)])
target.update(samples=[dict(ray(532),angle_deg=60,polarization="p"),dict(ray(700),angle_deg=35)])
job.update(rows=[target],instruments=[],error_axes=job["error_axes"][:1])
for b in solve(job)["result"]["boxes"]:
    lo,hi = b["ranges"][0]
    for coords in product(*b["box"]):
        assert lo <= _point(job,coords,set())["fractions"]["signal"] <= hi

# A flat pair of front/back layers on an incoherent air gap.
stack.update(layers=[layer],back_layers=[layer],substrate_thickness_nm=10000,coherence=0)
target.update(samples=[ray(800)])
for b in solve(job)["result"]["boxes"]:
    lo,hi = b["ranges"][0]
    for _,dd,u in product(*b["box"]):
        f = airy(800,100+dd,u)
        r = airy(800,100,-.75*u)
        assert lo <= (1-f)*(1-r)/(1-f*r) <= hi

# The same channel cannot tilt both ways across two independent readings.
stack.update(layers=[layer])
for key in ("back_layers","substrate_thickness_nm","coherence"):
    del stack[key]
for device in job["stacks"]:
    device.update(axes=[None],index_errors=[None])
job.update(rows=[fit,target,dict(fit,id="conflict",role="verify",counts=10+1000*reading(100,0,.5))],
           layer_radius_nm=[],instruments=[meter],error_axes=[dict(id="tilt",source="synthetic",resolution=.125)])
fit.update(counts=10+1000*reading(100,0,-.5))
result = solve(job)["result"]
assert result["initial"]["retained"] and result["conditioned"]["status"] == "excluded"
job["error_axes"].append(dict(id="second",source="synthetic",resolution=.125))
job["rows"][-1]["response_axis"] = "second"
assert solve(job)["result"]["conditioned"]["retained"]
