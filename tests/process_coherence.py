"""Shared coherence drift checked by an independent Airy intensity formula."""
from math import cos, pi
from os_photonics import solve
from os_photonics.process_receiver import solve as receive, _point

# Matched rear film shifts the output plane without reflecting.
plate = dict(layers=[],back_layers=[dict(n=1,thickness_nm=40,bounds_nm=[40,40])],
             substrate_n=2,substrate_thickness_nm=1500,coherence=.5)
device = dict(id="part",unit="A",stack=plate,axes=[None],method="taylor")
s = dict(wavelength_nm=600,angle_deg=0,polarization="s",weight=1,
         coherence_error=dict(axis="contrast",delta=.5))
p = dict(s,wavelength_nm=800,polarization="p",weight=2,coherence=.6,
         coherence_error=dict(axis="contrast",delta=-.3))


def airy(r,z):
    phase = 4*pi*2*1500/r["wavelength_nm"]
    g = (r.get("coherence",.5)+r["coherence_error"]["delta"]*z)/9
    return .8*(1-g*g)/(1-2*g*cos(phase)+g*g)


fit = dict(id="fit",device="part",quantity="T",role="fit",samples=[dict(s,efficiency=.7)],
           value=.7*airy(s,.5),abs_error=.04,response_mode="absolute")
verify = dict(id="verify",device="part",quantity="T",role="verify",samples=[p],
              value=airy(p,.5),abs_error=.003)
target = dict(id="signal",device="part",quantity="T",role="target",samples=[s,p],limits=[0,1])
job = dict(task="processcover",source="synthetic",kind="synthetic",stacks=[device],rows=[fit,verify,target],
           min_pass=1,layer_radius_nm=[],resolution_nm=1,max_boxes=511,
           error_axes=[dict(id="contrast",source="synthetic",resolution=.015625)])
result = solve(job)["result"]
assert 0<result["conditioned"]["retained"]<result["initial"]["retained"]
for box in result["boxes"]:
    for z in box["box"][1]:
        a,b = airy(s,z),airy(p,z)
        for (lo,hi),v in zip(box["ranges"],(.7*a,b,(a+2*b)/3)):
            assert lo<=v<=hi
        point = _point(job,[1,z],set())
        assert abs(point["fractions"]["signal"]-(a+2*b)/3)<1e-13
for conditioned in (False,True):
    out = receive(job=job,incident_W=dict(signal=.001),conditioned=conditioned)
    print(out["process_summary"]["retained"],out["bands"]["signal"]["outer_W"])
    assert out["feasible_samples"] and out["max_outside_fraction"]==0
for shift in (dict(axis="contrast",delta=.51),dict(axis="unknown",delta=.1)):
    try:
        solve(dict(job,rows=[dict(target,samples=[dict(s,coherence_error=shift)])]))
    except ValueError:
        continue
    raise AssertionError(shift)
