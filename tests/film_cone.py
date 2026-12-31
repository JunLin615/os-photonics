"""Independent scattering replay on a continuous cone and process box."""
from itertools import product
from os_photonics import solve
from os_photonics.film_seed import solve as seed
from os_photonics.film_accept import check
from os_photonics.utilities import guide

job = guide("film_seed")["example"]
stack = seed(**job)["design"]["result"]["products"][2]["stack"]
band = dict(id="cone",quantity="R",limits=[.98,1],angle_deg=0,range_nm=[582,618],
            angle_range_deg=[-5,12],scale_range=[.99,1.01])


def replay(w,angle,f,pol):
    films = [dict(layer,thickness_nm=layer["thickness_nm"]*f) for layer in stack["layers"]]
    return dict(stack,task="film",wavelength_nm=w,angle_deg=angle,layers=films,polarization=pol)


for pol in ("s","p"):
    out = check(stack,polarization=pol,**band)
    print(pol,out["status"],out["intervals"],out["outer"])
    assert out["status"]=="pass"
    jobs = [replay(w,a,f,pol) for w,a,f in product([582,597,618],[-5,0,6,12],[.99,1,1.01])]
    for r in solve(jobs):
        assert out["outer"][0]<=r["result"]["R"]<=out["outer"][1]
    out = check(stack,polarization=pol,max_intervals=2,**band)
    assert out["status"]=="unresolved" and out["unresolved_boxes"]
    out = check(stack,polarization=pol,**dict(band,angle_range_deg=[0,68]))
    assert out["status"]=="fail"
    r = solve(replay(out["wavelength_nm"],out["angle_deg"],out["scale"],pol))["result"]["R"]
    assert r<.98 and abs(r-out["value"])<1e-12
for bad in (dict(scale_range=[.001,1]),dict(angle_range_deg=[10,20]),dict(angle_range_deg=[-5,90])):
    try:
        check(stack,polarization="s",**dict(band,**bad))
    except ValueError:
        continue
    raise AssertionError(bad)
