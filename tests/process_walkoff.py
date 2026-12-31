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
targets = [dict(id=k,device="part",role="target",limits=[0,1],samples=rays,quantity=k)
           for k in ("R","T","A","substrate_A")]
targets.append(dict(targets[0],id="films",quantity="selected_A",layer_span=[0,2]))
job = dict(task="processcover",source="synthetic",kind="synthetic",stacks=[device],
           min_pass=1,layer_radius_nm=[],resolution_nm=1,max_boxes=511,
           error_axes=[dict(id="polish",source="synthetic",resolution=.015625)],rows=targets)
for z in (-1,.25,1):
    for ray in rays:
        plate = dict(stack,substrate_thickness_nm=120000+70*z,**ray)
        paths = solve(dict(task="walkoff",source="synthetic",stack=plate,
                           waist_nm=ray["waist_nm"],returns=48))["result"]
        local = dict(job,rows=[dict(t,samples=[ray]) for t in targets])
        v = _point(local,[1,z],set())["fractions"]
        assert abs(v["R"]-paths["reflection"]["total"])<2e-12
        assert abs(v["T"]-paths["transmission"]["total"])<2e-12
        assert abs(v["A"]-v["films"]-v["substrate_A"])<2e-12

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
               dict(rows=[dict(targets[0],samples=[dict(rays[0],waist_nm=0)])])):
    try:
        solve(dict(job,**change))
    except ValueError:
        continue
    raise AssertionError(change)
