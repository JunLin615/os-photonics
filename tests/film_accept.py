"""Continuous checks and independent scattering samples on each recipe."""
from math import sqrt
from os_photonics import solve as kernel
from os_photonics.film_seed import solve
from os_photonics.film_accept import check
from os_photonics.utilities import guide

job = guide("film_seed")["example"]
H,L = ["H",1],["L",1]
job["materials"]["A"] = dict(n=sqrt(1.5),bounds_nm=[50,200])
job["materials"]["B"] = dict(n=sqrt(1.5*(3+sqrt(8))),bounds_nm=[30,100])
job.update(tick_nm=None,scenarios=[dict(id="thin",relative=-.01)])

for name,pattern,lo,hi,substrate,span in [
        ("AR",[["A",1]],0,.001,1.5,[580,620]),
        ("HR",[H,L]*6,.98,1,1.5,[570,630]),
        ("splitter",[["B",1]],.49,.51,1.5,[580,620]),
        ("narrow",[H,L]*5+[["H",2]]+[L,H]*5,.95,1,1,[555,580])]:
    band = dict(id="left",quantity="R",limits=[lo,hi],angle_deg=0,polarization="s",range_nm=span)
    bands = [band]
    if name=="narrow":
        bands.extend([dict(band,id="right",range_nm=[620,645]),
                      dict(band,id="hole",range_nm=[580,620]),
                      dict(band,id="coarse",max_intervals=1)])
    recipe = dict(id=name,wavelength_nm=600,angle_deg=0,quarters=pattern)
    result = solve(**dict(job,stack=dict(substrate_n=substrate),recipes=[recipe],bands=bands))
    checks = result["continuous"][0]["checks"]
    assert len(result["continuous"])==2
    print(name,[(c["status"],c.get("intervals"),c.get("outer")) for c in checks])
    assert checks[0]["status"]=="pass"
    stack = result["design"]["result"]["products"][0]["stack"]
    requests = []
    for b,c in zip(bands,checks):
        if c["status"]=="pass":
            a,d = b["range_nm"]
            requests.extend(dict(stack,task="film",angle_deg=0,polarization="s",
                                 wavelength_nm=a+(d-a)*i/32) for i in range(33))
            for answer in kernel(requests):
                assert c["outer"][0]<=answer["result"]["R"]<=c["outer"][1]
            requests.clear()
    if name=="narrow":
        assert [c["status"] for c in checks]==["pass","pass","fail","unresolved"]
        assert checks[2]["wavelength_nm"]==600 and checks[2]["value"]<1e-12

table = dict(samples=[[550,1.22,0],[590,1.28,0],[650,1.4,0]],source="synthetic")
stack = dict(substrate_n=1.5,layers=[dict(n=table,thickness_nm=100)])
kwargs = dict(band,angle_deg=64,polarization="p",quantity="T",limits=[.8,1],range_nm=[550,650])
out = check(stack,**kwargs)
assert out["status"]=="pass" and out["intervals"]>=2
for ans in kernel([dict(stack,task="film",angle_deg=64,polarization="p",wavelength_nm=w)
                   for w in range(550,651)]):
    assert out["outer"][0]<=ans["result"]["T"]<=out["outer"][1]
for bad in [dict(stack,exit_n=1),dict(stack,substrate_n=[1.5,.01])]:
    try:
        check(bad,**kwargs)
    except ValueError:
        continue
    raise AssertionError(bad)
