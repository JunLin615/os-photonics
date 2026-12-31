"""A common thickness axis survives serial R/T propagation offline."""
from copy import deepcopy
from math import sin,pi
from os_photonics import process_lots,process_table
from os_photonics.utilities import guide

study = guide("process_lots")["example"]
ray = dict(wavelength_nm=400,angle_deg=0,polarization="s")
layer = dict(material_id="H",thickness_nm=125,bounds_nm=[90,160])
devices = [dict(id=name,unit="pair",axes=[0],stack=dict(substrate_n=1,layers=[layer]))
           for name in ("splitter","filter")]
rows = [dict(id=q,quantity=q,device=d["id"],limits_W=[0,.001],samples=[dict(ray,power_W=.001)])
        for q,d in zip("RT",devices)]
study["systems"] = [dict(id="pair",source="synthetic",stacks=devices,rows=rows,
                         layer_radius_nm=[10],resolution_nm=.5,export_table=True)]
table = process_lots.solve(**study)["systems"][0]["table"]
route = dict(id="camera",limits_W=[0,.00024],paths=[dict(power_W=.001,
             steps=[dict(channel=q,ray=ray) for q in "RT"])])
out = process_table.read(table=table,rows=[route])
lo,hi = out["channels"][0]["predicted_W"]
single = process_table.read(table=table,rows=rows)
a,b = [c["predicted_W"][1] for c in single["channels"]]
print(lo,hi,a*b/.001,out["acceptance"])
assert hi<.00024<a*b/.001 and out["acceptance"]=="pass"
for i in range(201):
    t = 1/(1+9/16*sin(4*pi*(115+i/10)/400)**2)
    assert lo<=.001*t*(1-t)<=hi
bad = deepcopy(route)
bad["paths"][0]["steps"][1]["ray"] = dict(ray,angle_deg=8)
gap = process_table.read(table=table,rows=[bad])
assert gap["acceptance"]=="unresolved" and gap["channels"][0]["uncovered_W"]==.001
bad["paths"][0]["steps"][1]["ray"] = dict(ray,polarization="p")
try:
    process_table.read(table=table,rows=[bad])
except ValueError:
    pass
else:
    raise AssertionError("basis change")
