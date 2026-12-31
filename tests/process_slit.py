"""Continuous spacer error and Gaussian walkoff against explicit path sums."""
from os_photonics import solve
from os_photonics.process_receiver import solve as receive, _point


def layer(n,d):
    return dict(n=n,thickness_nm=d,bounds_nm=[d,d])


stack = dict(substrate_n=1.52,substrate_thickness_nm=120000,exit_n=1.15,
             alpha_power_m_inv=270,coherence=.8,layers=[layer([2,.02],65)],
             back_layers=[layer([1.9,.08],120)])
device = dict(id="part",unit="A",method="taylor",stack=stack,axes=[None,None],
              substrate_error=dict(axis="polish",delta_nm=70))
rays = [dict(polarization="s",angle_deg=35,wavelength_nm=532,weight=1,waist_nm=125000),
        dict(polarization="p",angle_deg=-28,wavelength_nm=720,weight=1,waist_nm=62000,coherence=1)]
for ray in rays:
    ray["slit_nm"] = [-50000,85000]
targets = [dict(id=k,device="part",role="target",limits=[0,1],samples=rays,quantity=k)
           for k in ("R","T")]
job = dict(task="processcover",source="synthetic",kind="synthetic",stacks=[device],
           min_pass=1,layer_radius_nm=[],resolution_nm=1,max_boxes=511,
           error_axes=[dict(id="polish",source="synthetic",resolution=.015625)],rows=targets)
for z in (-1,.25,1):
    for ray in rays:
        plate = dict(stack,substrate_thickness_nm=120000+70*z,**ray)
        paths = solve(dict(task="walkoff",source="synthetic",stack=plate,
                           waist_nm=ray["waist_nm"],slit_nm=ray["slit_nm"],returns=48))["result"]
        local = dict(job,rows=[dict(t,samples=[ray]) for t in targets])
        v = _point(local,[1,z],set())["fractions"]
        assert abs(v["R"]-paths["reflection"]["slit"]["passed"])<2e-12
        assert abs(v["T"]-paths["transmission"]["slit"]["passed"])<2e-12

truth = _point(job,[1,.25],set())["fractions"]
extra = dict(id="extra",device="part",role="verify",quantity="T",samples=rays,
             value=truth["T"],abs_error=.001)
job.update(rows=targets+[extra])
result = solve(job)["result"]
assert 0<result["conditioned"]["retained"]<result["initial"]["retained"]
for box in result["boxes"]:
    a,b = box["box"][1]
    for z in (a,(a+b)/2,b):
        v = _point(job,[1,z],set())["fractions"]
        for t,(lo,hi) in zip(targets,box["ranges"]):
            assert lo<=v[t["id"]]<=hi
for conditioned in (False,True):
    r = receive(job=job,incident_W={t["id"]:.001 for t in targets},conditioned=conditioned)
    print(r["process_summary"]["retained"],r["bands"]["T"]["outer_W"])
    assert r["feasible_samples"] and r["max_outside_fraction"]==0
for change in (dict(stacks=[dict(device,substrate_error=dict(axis="polish",delta_nm=120000))]),
               dict(rows=[dict(targets[0],samples=[dict(rays[0],slit_nm=[1,1])])])):
    try:
        solve(dict(job,**change))
    except ValueError:
        continue
    raise AssertionError(change)

# At normal incidence each path has the same center. A slit of ±w/2
# therefore multiplies the whole-plane answer by one standard deviation mass.
from math import erf, sqrt
normal = dict(rays[0],angle_deg=0,coherence=0,slit_nm=[-62500,62500])
whole = dict(normal)
del whole["slit_nm"]
for t in targets:
    rows = [dict(t,id=name,samples=[r]) for name,r in zip(("one","all"),(normal,whole))]
    report = receive(job=dict(job,rows=rows),incident_W={"one":1,"all":1})
    bands = report["bands"]
    assert report["max_outside_fraction"]==0
    for x,y in zip(bands["one"]["sampled_W"],bands["all"]["sampled_W"]):
        assert abs(x-erf(1/sqrt(2))*y)<1e-13
