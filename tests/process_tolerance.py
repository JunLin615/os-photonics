"""Offline minimum demonstrated cost for a pair of tolerance controls."""
from copy import deepcopy
from os_photonics import process_lots, process_table
from os_photonics.utilities import guide

study = guide("process_lots")["example"]
layer = dict(material_id="H",thickness_nm=75,bounds_nm=[50,100])
device = dict(id="P",unit="plate",axes=[None,None],stack=dict(substrate_n=1,layers=[layer,layer]),
              layer_errors_nm=[[-8,8],[-8,8]])
rows = [dict(id="leak",device="P",quantity="T",limits_W=[0,.00065],
             samples=[dict(wavelength_nm=400,angle_deg=0,polarization="s",power_W=.001)])]
system = dict(id="new",source="synthetic",resolution_nm=1,layer_radius_nm=[],
              export_table=True,stacks=[device],rows=rows)
study["systems"] = [system]
options = [dict(id=name,device="P",layer=i,limits_nm=[-r,r],cost=c)
           for name,i,r,c in (("front",0,2,4),("second",1,2,7),("tight",0,1,10))]
table = process_lots.solve(**study)["systems"][0]["table"]
out = process_table.plan(table=table,rows=rows,options=options)
print(out)
assert out["baseline"]["acceptance"]=="unresolved"
assert out["accepted"]==dict(selected=["front","second"],cost=11,boxes=16)
assert out["lowest_unresolved"]["cost"]==0
assert sum(out["counts"].values())==6
# Direct solves at each offered combination.
for a in (None,0,2):
    for b in (None,1):
        case = deepcopy(study)
        intervals = case["systems"][0]["stacks"][0]["layer_errors_nm"]
        for i in (a,b):
            if i is not None:
                intervals[options[i]["layer"]] = options[i]["limits_nm"]
        decision = process_lots.solve(**case)["systems"][0]["decision"]
        assert (decision=="pass")== (a is not None and b is not None)
study["lots"][-1]["readings"]["witness"]["value"] = .18
bad = process_lots.solve(**study)["systems"][0]["table"]
held = process_table.plan(table=bad,rows=rows,options=options)
assert held["blind_pass"]==out["blind_pass"] and held["accepted"] is None
assert out["prediction"]["channels"][0]["predicted_W"][1] <= .00065
