"""Analyzed continuous bounds against independent s,p film calculations."""
from cmath import exp
from itertools import product
from math import sqrt
from os_photonics import solve
from os_photonics.film_accept import check, readout

a,b = [[1,0],[0,1]],[[1,0],[0,-1]]
band = dict(id="signal",angle_deg=36,angle_range_deg=[35,37],range_nm=[598,602],
            polarization=a,analyzer=b,phase_halfwidth_rad=.01,
            quantity="t_analyzed",incident_W=.001,responsivity_A_W=[.4,.41],
            max_fraction_width=.003)
layer = dict(n=[2,.06],thickness_nm=78)
stack = dict(substrate_n=1.5,layers=[layer])
bins = [band,dict(band,id="leak",range_nm=[531,533],quantity="r_analyzed",incident_W=.0002,
                  analyzer=[[1,0],[1,0]],max_fraction_width=.03)]
args = dict(source="synthetic",bins=bins,scale_range=[.999,1.001],layer_errors_nm=[[-.1,.1]])
out = readout(stack,limits_A=[0,.001],**args)
assert out["status"]=="pass"
print(out["current_A"])
for row in out["bins"]:
    spec = row["bin"]
    port = spec["quantity"][0]
    channel = port.upper()
    analyzer = [complex(*z).conjugate()/sqrt(2) for z in spec["analyzer"]]
    cases = product(spec["range_nm"],spec["angle_range_deg"],[.999,1.001],[-.1,.1])
    refs = [o["result"] for o in solve([
        dict(task="film",angle_deg=x,wavelength_nm=w,polarization=p,substrate_n=1.5,
             layers=[dict(layer,thickness_nm=78*s+e)]) for w,x,s,e in cases for p in "sp"])]
    assert row["fraction"]["status"]=="pass"
    for s,p in zip(refs[::2],refs[1::2]):
        for offset in [-.01,0,.01]:
            z = sum(v*sqrt(r[channel]/2)*exp(1j*r[port+"_phase_rad"])*u
                    for v,r,u in zip(analyzer,[s,p],[1,1j*exp(1j*offset)]))
            low,high = row["fraction"]["outer"]
            assert low<=abs(z)**2<=high
low,high = out["current_A"]
assert readout(stack,limits_A=[0,.5*low],**args)["status"]=="fail"
assert readout(stack,limits_A=[0,(low+high)/2],**args)["status"]=="unresolved"
bare = dict(id="crossed",angle_deg=0,range_nm=[500,600],quantity="t_analyzed",
            polarization=a,analyzer=b,limits=[0,1e-20])
assert check(dict(substrate_n=1.5),**bare)["status"]=="pass"
assert check(dict(substrate_n=1.5),**dict(bare,analyzer=a))["status"]=="fail"
assert check(dict(substrate_n=1.5),**dict(bare,phase_halfwidth_rad=.1,max_intervals=2))["status"]=="unresolved"
