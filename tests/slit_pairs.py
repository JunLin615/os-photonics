"""Independent checks against shifted engine outputs from a uniform sphere."""
from os_photonics import solve
from os_photonics.utilities import guide
from os_photonics.slit_pairs import directions

q = guide("slit_pairs")["example"]
report = directions(**q)
assert report["status"]=="computed"
for p,r in zip(q["pairs"],report["pairs"]):
    assert r["offset"]<1e-16 and r["gain"]<1e-16
    w = [complex(*z) for z in r["weights"]]
    assert abs(sum(map(abs,w))-1)<1e-14
    job = dict(task="radialsphere",source="synthetic",steps=256,max_order=12,
               wavelength_nm=420,force_irradiance_W_m2=1,slit_half_deg=.5,
               counter=dict(amplitude=p["counter"]),layers=[dict(outer_nm=142.08,n=[1.5,.01])],
               angles_deg=[p["angle_deg"]+x for x in (-.001,0,.001)])
    fields = solve(job)["result"]["standing"]["slit"]["angular"]
    projections = [sum(a*complex(*f[k]) for a,k in zip(w,("S1","S2"))) for f in fields]
    assert abs(projections[1])<1e-9
    assert abs((projections[2]-projections[0]).real)<1e-10
    assert max(abs(v.real) for v in projections)<=r["remainder"]
try:
    directions(**dict(q,pairs=[dict(q["pairs"][0],observed=[1,0])]))
except ValueError:
    pass
else:
    raise AssertionError("accepted observation")
