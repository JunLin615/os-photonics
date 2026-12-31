"""Passive phase synthesis, continuous enclosure and scattering replay."""
from itertools import product
from os_photonics import solve
from os_photonics.film_accept import check
from os_photonics.film_seed import solve as seed
from os_photonics.utilities import guide

job = guide("film_seed")["example"]
table = dict(source="synthetic",samples=[[575,2,.15],[600,2.02,.16],[625,2.05,.175]])
job["materials"]["H"]["n"] = table
job["recipes"] = [dict(id="absorber",angle_deg=28,wavelength_nm=600,quarters=[["H",1]])]
bands = [dict(id=q+pol,quantity=q,polarization=pol,limits=limits,angle_deg=28,
              range_nm=[590,610],angle_range_deg=[26,30],scale_range=[.99,1.01])
         for pol in "sp" for q,limits in zip("RTA",([.03,.45],[.36,.85],[.08,.4]))]
out = seed(**job,bands=bands)
assert len(out["continuous"])==2
for item,design in zip(out["continuous"],out["design"]["result"]["products"]):
    stack = design["stack"]
    def replay(w,a,f,p):
        layers = [dict(l,thickness_nm=f*l["thickness_nm"]) for l in stack["layers"]]
        return dict(stack,task="film",layers=layers,angle_deg=a,wavelength_nm=w,polarization=p)
    jobs = [replay(*args) for args in product([590,600,610],[26,28,30],[.99,1,1.01],"sp")]
    answers = solve(jobs)
    for b,c in zip(bands,item["checks"]):
        print(item["id"],b["id"],c["status"],c.get("intervals"),c.get("outer"),c.get("value"))
        assert c["status"]=="pass"
        for ray,ans in zip(jobs,answers):
            if ray["polarization"]==b["polarization"]:
                assert c["outer"][0]<=ans["result"][b["quantity"]]<=c["outer"][1]
    bad = check(stack,**dict(bands[-1],limits=[0,.05]))
    assert bad["status"]=="fail"
    actual = solve(replay(bad["wavelength_nm"],bad["angle_deg"],bad["scale"],"p"))["result"]["A"]
    assert abs(actual-bad["value"])<1e-12
    assert check(stack,**dict(bands[-1],max_intervals=2))["status"]=="unresolved"
