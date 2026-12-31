"""Continuous process to watts, with analytic interior and boundary extremes."""
from math import sin, pi, isclose
from os_photonics.phase_design import solve as design
from os_photonics.process_receiver import solve

# 532 nm quarter wave at n=2. Discrete recipe grid includes 66.5 nm.
recipe = design(source="synthetic quarter wave", tick_nm=.5, bounds_nm=[[40,100]],
                stack=dict(layers=[dict(n=2,thickness_nm=55)], substrate_n=1),
                targets=[dict(wavelength_nm=532, polarization="s", targets={"R":[.36,.001]})])
assert recipe["ticks"] == [133]
stack = recipe["stack"]
stack["layers"][0]["bounds_nm"] = [40,100]
meter = dict(id="raw",source="synthetic",gain_counts=[800,1200],dark_counts=[0,30],
             references=[dict(power=p,counts=20+p*1000,error_counts=1) for p in (0,1)])
def row(name,role,w,quantity,**kwargs):
    return dict(id=name,device="sample" if role=="fit" else "part",role=role,quantity=quantity,
                samples=[dict(wavelength_nm=w,angle_deg=0,polarization="s",weight=1)],**kwargs)

job = dict(task="processcover",source="synthetic process",kind="synthetic",min_pass=1,
           layer_radius_nm=[6], resolution_nm=.25, instruments=[meter],
           stacks=[dict(id="sample",stack=stack,axes=[0]),dict(id="part",stack=stack,axes=[0],unit="A")],
           rows=[row("witness","fit",532,"R",instrument="raw",counts=380,error_counts=8),
                 row("pump","target",532,"T",limits=[0,.65]),
                 row("signal","target",800,"T",limits=[.6,1]),
                 row("measure","verify",532,"R",instrument="raw",counts=380,error_counts=1),
                 row("blind","holdout",800,"R",instrument="raw",counts=20,error_counts=2)])
watts = dict(pump=.001,signal=.0002)
base = solve(job=job,incident_W=watts)
assert base["max_outside_fraction"] == 0
assert not base["process_summary"]["holdouts"][0]["overlap"]
for name,w in [("pump",532),("signal",800)]:
    band = base["bands"][name]
    def airy(d):
        return watts[name]*16/(16+9*sin(4*pi*d/w)**2)
    exact = list(map(airy,(60.5,66.5,72.5)))
    assert all(isclose(x,y,abs_tol=1e-15) for x,y in zip(band["sampled_W"],(min(exact),max(exact))))
    assert band["outer_W"][0] <= min(exact) <= max(exact) <= band["outer_W"][1]
checked = solve(job=job,incident_W=watts,conditioned=True)
assert 0 < checked["feasible_samples"] < base["feasible_samples"]
assert checked["bands"]["pump"]["sampled_W"][1] < base["bands"]["pump"]["sampled_W"][1]
print(base["bands"]["pump"]["sampled_W"],checked["bands"]["pump"]["sampled_W"])
job["rows"][3]["counts"] = 10
assert solve(job=job,incident_W=watts,conditioned=True)["bands"]["pump"]["outer_W"] is None

# Dispersive loss, two independent shifts, mixed s/p rays.
job["rows"][3].update(counts=380,error_counts=500)
job["rows"][0].update(error_counts=500)
stack["layers"][0]["n"] = dict(source="synthetic",samples=[[500,2,.03],[850,2.1,.02]])
stack["layers"].append(dict(n=1.4,thickness_nm=70,bounds_nm=[65,75]))
for device in job["stacks"]:
    device.update(method="taylor",axes=[0,1])
job.update(layer_radius_nm=[.5,.5],resolution_nm=.5)
job["rows"].append(row("heat","target",532,"A",limits=[0,.2]))
for r in job["rows"]:
    r["samples"].append(dict(r["samples"][0],angle_deg=35,polarization="p",weight=3))
lossy = solve(job=job,incident_W=dict(watts,heat=.001),conditioned=True)
assert lossy["max_outside_fraction"] == 0 and lossy["feasible_samples"] == 12
assert 0 < min(lossy["bands"]["heat"]["sampled_W"])
