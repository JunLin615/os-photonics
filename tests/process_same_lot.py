"""Synthetic raw witness to same-lot hot transmission, independent Airy fixed point."""
import json
from math import pi
from cmath import exp
from os_photonics import process_lots,process_film,process_feedback,process_table
from os_photonics.utilities import guide


def airy(depth,rise=0):
    n = 2+.001*rise+.04j
    q = exp(2j*pi*n*depth/400)
    a = (1-n)/(1+n)
    return abs(a*(1-q*q)/(1-a*a*q*q))**2,abs((1-a*a)*q/(1-a*a*q*q))**2


study = guide("process_lots")["example"]
study["models"] = [dict(id="lossy",source="synthetic",indices={"H":[2,.04]})]
job = study["job"]
job["stacks"][0]["method"] = "taylor"
sample = dict(wavelength_nm=400,angle_deg=0)
for row in job["rows"]:
    row["samples"][0].update(sample)
study["lots"].pop(1)
for lot in study["lots"]:
    del lot["readings"]
system = dict(id="part",source="synthetic",same_lot="C",export_table=True,export_process_boxes=True,
    stacks=job["stacks"],resolution_nm=job["resolution_nm"],layer_radius_nm=job["layer_radius_nm"],
    rows=[dict(id="T",device="coating",quantity="T",limits_W=[.000743,.000748],
               samples=[dict(sample,polarization="s",power_W=.001)])])
study.update(calibration_ranges=True,process_regions=True,systems=[system],
    shared_instruments=[dict(id="M",source="synthetic",gain_counts=[900,1100],dark_counts=[0,0],drift_counts_s=[0,0])])
header = "acquisition,instrument,time_s,lot,row,power,counts,error_counts\n"
raw = study["raw_csv"] = dict(source="synthetic",text=header+
    f"open,M,0,,,1,1000,0\na,M,0,A,witness,,{1000*airy(72)[0]},2\n")
plan = process_lots.solve(**study,plan_only=True)
study["protocol_sha256"] = plan["protocol_sha256"]
raw["holdout"] = dict(source="synthetic",text=header+f"c,M,1,C,witness,,{1000*airy(78)[0]},2\n")
out = process_lots.solve(**study)
post = process_lots.posterior(json.loads(json.dumps(out)))
view, = post["systems"]
before = out["systems"][0]["models"][0]["boxes"]
after = view["models"][0]["boxes"]
print(before,after,post["status"],view["channels"])
assert before==plan["systems"][0]["models"][0]["boxes"] and 0<after<before
assert out["acceptance"]["part"]=="unresolved" and post["acceptance"]["part"]=="pass"
bundle = process_film.bind(study=study,system_id="part",conditioning="joint",enclose=True,
                           films=[dict(device="coating",samples=[sample])],max_samples=after)
path = dict(power_W=.001,jones=[[1,0],[0,0]],steps=[dict(channel="coating.front.T",
                                                       ray=dict(sample,polarization="jones"))])
rows = [dict(id="current",paths=[dict(path,port="+",responsivity_A_W=.7)],limits_A=[0,.001])]
hot = process_feedback.solve(bundle=bundle,paths=[path],rows=rows,source="synthetic",steps=4,
    layers=[dict(device="coating",layer=0,max_rise_K=20,dn_K_inv=.001)],response_K_W=[[30000]])
assert hot["status"]=="enclosed"
receiver = process_table.replay(bundle=hot["bundle"],rows=rows)
assert receiver==hot["receiver"] and receiver["conditioning"]["same_lot"]=="C"
links = receiver["conditioning"]["cell_regions"]["lossy"]
regions = post["process_regions"][0]["regions"]
boxes = view["table"]["data"]["models"][0]["process_boxes"]
rise = 0
for _ in range(20):
    r,t = airy(78,rise)
    rise = 30*(1-r-t)
found = False
for box,refs,cell in zip(boxes,links,receiver["cells"],strict=True):
    assert refs and all(box in regions[x["region"]]["lots"]["C"]["boxes"] for x in refs)
    assert box[1][0]>0
    if box[1][0]<=3<=box[1][1]:
        lo,hi = cell["channels"][0]["predicted_A"]
        print(rise,.0007*t,lo,hi)
        assert lo<=.0007*t<=hi
        found = True
assert found

study.pop("protocol_sha256")
system["layer_radius_nm"] = [4]
try:
    process_lots.solve(**study)
except ValueError as exc:
    assert "identical layer_radius_nm" in str(exc)
else:
    raise AssertionError("accepted another process grid")

# A different design and partition. The tooling model maps +3 nm on the
# witness to -6 nm on the part. Its second coating error remains independent.
held = raw.pop("holdout")
device = dict(id="optic",unit="part",method="taylor",axes=[1,0],
              stack=dict(substrate_n=1,layers=[
                  dict(material_id="H",thickness_nm=110,bounds_nm=[100,120]),
                  dict(material_id="H",thickness_nm=20,bounds_nm=[19,21])]))
link = dict(job="layer:0",system="layer:1",sign=-1)
system.update(layer_radius_nm=[1,10],resolution_nm=1,stacks=[device],latent_axes=[link])
system["rows"][0]["device"] = "optic"
plan = process_lots.solve(**study,plan_only=True)
study["protocol_sha256"] = plan["protocol_sha256"]
raw["holdout"] = held
out = process_lots.solve(**study)
view, = process_lots.posterior(json.loads(json.dumps(out)))["systems"]
data = view["table"]["data"]
boxes = data["models"][0]["process_boxes"]
print(out["systems"][0]["models"][0]["boxes"],len(boxes),view["channels"])
assert all(b[2][1]<0 for b in boxes)
assert len(boxes)==len(data["conditioning"]["cell_regions"]["lossy"])
bundle = process_film.bind(study=study,system_id="part",conditioning="joint",enclose=True,
                           films=[dict(device="optic",samples=[sample])])
path["steps"][0]["channel"] = "optic.front.T"
result = process_table.replay(bundle=bundle,rows=rows)
for shift in (-1,0,1):
    signal = .0007*airy(124+shift)[1]
    assert any(a<=signal<=b for box,cell in zip(boxes,result["cells"],strict=True)
               if box[1][0]<=shift<=box[1][1] and box[2][0]<=-6<=box[2][1]
               for a,b in [cell["channels"][0]["predicted_A"]])
link["sign"] = 1
try:
    process_lots.solve(**study)
except ValueError as exc:
    assert "protocol changed" in str(exc)
else:
    raise AssertionError("latent link changed after holdout")
