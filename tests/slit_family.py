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

from os_photonics.slit_family import transport
from subprocess import check_output
import sys
import json

options = {k:q[k] for k in ("wavelength_nm","radius_nm","n","max_order","radius_error_nm",
                             "index_radius","slit_half_deg","offset_limit_deg")}
options["wavelength_nm"] = 400
options["design"] = [{k:v for k,v in row.items() if k!="observed"} for row in q["readings"]]
out = transport(**options)
assert out["status"]=="computed" and out["rank"]==4
assert out == json.loads(check_output([sys.executable,"-I","-m","os_photonics.slit_family"],
                                      input=json.dumps(options),text=True))
projected = [dict(row,weight=w) for row,w in zip(q["readings"],out["weights"])]
cost = bound(**dict(q,wavelength_nm=400,readings=projected))["cost"]
assert cost["index"] < 1e-15 and cost["offset"] < 1e-15
try:
    transport(**dict(options,design=q["readings"]))
except ValueError:
    pass
else:
    raise AssertionError("accepted observations")
expanded = bound(**q,observation_error=2e-6,differential_gain=1e-6,differential_offset_deg=.00002)
assert .00010338 < expanded["lower"] < .00010339

shared = {row["group"]:"a" for row in q["readings"]}
for key in ("gain_links","offset_links"):
    result = bound(**q,**{key:shared})
    assert result["lower"]+1e-15 >= r["lower"]
    try:
        bound(**q,**{key:{}})
    except ValueError:
        continue
    raise AssertionError("accepted missing links")

# Opposite projections on the exact same field cancel the common
# coefficient defect even with independent observation budgets.
one = dict(q["readings"][0],weight=[1,0])
two = dict(one,weight=[-1,0])
zero = dict(q,readings=[one,two],gain_error=0,offset_limit_deg=0)
before = bound(**zero)["cost"]["remainder"]
after = bound(**zero,correlated=True)["cost"]["remainder"]
assert 0<=after<before*1e-3
assert bound(**q,correlated=True)["lower"]>=r["lower"]
