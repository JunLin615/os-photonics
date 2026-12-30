"""Run from an installed package."""
from os_photonics.slit_family import bound
from os_photonics.utilities import guide

q = guide("slit_family")["example"]
r = bound(**q)
assert r["status"]=="excluded" and .00010695 < r["lower"] < .00010698
assert bound(**dict(q,margin=.00001))["status"]=="unresolved"
rows = [dict(v,group=str(i)) for i,v in enumerate(q["readings"])]
assert bound(**dict(q,readings=rows))["status"]=="unresolved"
scaled = [dict(v,weight=[10*z for z in v["weight"]]) for v in rows]
assert bound(**dict(q,readings=scaled))["status"]=="unresolved"
for bad in (dict(margin=-1),dict(offset_limit_deg=50),
            dict(readings=[dict(rows[0],weight=[0,0])])):
    try:
        bound(**dict(q,**bad))
    except ValueError:
        continue
    raise AssertionError("accepted invalid projection")
