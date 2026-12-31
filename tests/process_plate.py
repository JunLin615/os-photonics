"""Synthetic rear extinction, independent characteristic matrices and power bounds."""
from itertools import product
from math import cos, sin, pi, radians, sqrt
from os_photonics.lot_receiver import _powers
from os_photonics import solve
from os_photonics.process_receiver import solve as receive, _point


def layer(n, d):
    return dict(n=n,thickness_nm=d,bounds_nm=[d-5,d+5])


stack = dict(substrate_n=1.52,substrate_thickness_nm=120000,exit_n=1.15,
             alpha_power_m_inv=270,coherence=.4,
             layers=[layer([2,.02],65),layer(1.4,84)],
             back_layers=[layer([1.9,.08],120),layer([2.12,.015],47)])
device = dict(id="part",unit="A",method="taylor",stack=stack,axes=[None,None,0,None],
              index_errors=[dict(axis="lot",delta_k=-.003),None,
                            dict(axis="lot",delta_n=.01,delta_k=.05),None])
s = dict(polarization="s",angle_deg=19,wavelength_nm=532,weight=1)
p = dict(polarization="p",angle_deg=48,wavelength_nm=720,weight=2,coherence=1)
i = dict(s,angle_deg=0,coherence=0)
rays = [s,p,i]


def target(name,span=None):
    return dict(id=name,device="part",role="target",samples=rays,limits=[0,1],
                **(dict(quantity="selected_A",layer_span=span) if span else dict(quantity=name)))


targets = [target("R"),target("T"),target("A"),target("rear",[2,4]),target("front",[0,2]),
           target("middle",[1,3]),target("substrate_A")]
job = dict(task="processcover",source="synthetic",kind="synthetic",stacks=[device],
           min_pass=1,layer_radius_nm=[.2],resolution_nm=.2,max_boxes=1023,
           error_axes=[dict(id="lot",source="synthetic",resolution=.015625)],rows=targets)
# Check every cut against the separate scattering and internal layer-loss solver.
for z in (-1,.5,1):
    d = .2*z
    front = [layer([2,.02-.003*z],65),stack["layers"][1]]
    back = [layer([1.9+.01*z,.08+.05*z],120+d),stack["back_layers"][1]]
    for ray in rays:
        result = solve(dict(stack,task="backside",layers=front,back_layers=back,
                            layer_absorption=True,**ray))["result"]
        single = dict(job,rows=[dict(row,samples=[ray]) for row in targets])
        values = _point(single,[1,d,z],set())["fractions"]
        expected = dict(R=result["R"],T=result["T"],A=result["A"],
                        front=result["front_A"],rear=result["back_A"],substrate_A=result["substrate_A"],
                        middle=result["front_layers_A"][1]+result["back_layers_A"][0])
        assert max(abs(v-expected[k]) for k,v in values.items()) < 2e-12
        assert abs(values["A"]-values["front"]-values["rear"]-result["substrate_A"]) < 2e-12

# Blind conflict must not condition the domain. The second calibrated reading
# independently rejects some but not all process boxes.
truth = _point(job,[1,0,.5],set())["fractions"]
meter = dict(id="meter",source="synthetic",gain_counts=[900,1100],dark_counts=[0,30],
             references=[dict(power=v,counts=20+1000*v,error_counts=.2) for v in (0,1)])


def reading(name,role,key,error):
    return dict(id=name,device="part",role=role,quantity=key,instrument="meter",
                response_mode="absolute",samples=[dict(r,efficiency=.8) for r in rays],
                counts=20+800*truth[key],error_counts=error)


fit = reading("witness","fit","T",25)
verify = reading("extra","verify","T",4)
blind = dict(reading("blind","holdout","R",1),counts=900)
job.update(rows=[fit,verify,blind]+targets,instruments=[meter])
report = solve(job)["result"]
assert not report["budget"] and not report["initial"]["holdouts"][0]["overlap"]
assert 0 < report["conditioned"]["retained"] < report["initial"]["retained"]
for b in report["boxes"]:
    for coords in product(*b["box"]):
        values = _point(job,coords,set())["fractions"]
        for row,(lo,hi) in zip(targets,b["ranges"][3:]):
            assert lo<=values[row["id"]]<=hi
for flag in (False,True):
    out = receive(job=job,incident_W={r["id"]:.001 for r in targets},conditioned=flag)
    band = out["bands"]["rear"]
    print(out["process_summary"]["retained"],band["outer_W"],band["sampled_W"])
    assert out["max_outside_fraction"]==0 and out["feasible_samples"]
    lo,hi = band["outer_W"]
    assert lo <= truth["rear"]*.001 <= hi
    if not flag:
        initial = hi-lo
    else:
        assert hi-lo < initial


for change in (dict(stack=dict(stack,coherence=-.1)),dict(stack=dict(stack,substrate_n=[1.5,.01])),
               dict(index_errors=[None,None,dict(axis="lot",delta_k=.09),None])):
    try:
        solve(dict(job,stacks=[dict(device,**change)]))
    except ValueError:
        continue
    raise AssertionError(change)

# A separate coherent full-stack quadrature checks the wrapped-Cauchy average
# without using its geometric moment formulas. Vary only spacer phase.
plate = dict(stack,alpha_power_m_inv=0)
local = dict(job,stacks=[dict(device,stack=plate)],rows=[dict(t,samples=[s]) for t in targets])
point = _point(local,[1,0,0],set())["fractions"]
q = sqrt(plate["substrate_n"]**2-sin(radians(s["angle_deg"]))**2)
mu = plate["coherence"]
integral = dict(R=0,T=0)
for j in range(64):
    phase = 2*pi*j/64
    gap = layer(plate["substrate_n"],plate["substrate_thickness_nm"]+phase*532/(4*pi*q))
    films = plate["layers"]+[gap]+plate["back_layers"]
    indices = [(l["thickness_nm"],[(532,complex(*l["n"]) if isinstance(l["n"],list) else l["n"])])
               for l in films]
    rt = _powers(dict(substrate_n=plate["exit_n"]),indices,s,"s")
    for key in integral:
        integral[key] += rt[key]*(1-mu**2)/(1+mu**2-2*mu*cos(phase))/64
assert max(abs(integral[k]-point[k]) for k in integral)<2e-12
