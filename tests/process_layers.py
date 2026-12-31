"""Independent layer intervals on top of tool drift, from lots to a new design."""
from itertools import product
from math import pi, sin
from os_photonics import solve, process_lots, process_receiver, process_table
from os_photonics.utilities import guide

study = guide("process_lots")["example"]
study["job"]["stacks"][0]["layer_errors_nm"] = [[-1,.5]]
study["job"]["layer_radius_nm"] = [.5]
study["job"]["resolution_nm"] = .125
layer = dict(material_id="H",thickness_nm=75,bounds_nm=[50,100])
device = dict(id="product",unit="plate",axes=[0,0],stack=dict(substrate_n=1,layers=[layer,layer]),
              layer_errors_nm=[[-1,.5],[0,1]])
row = dict(id="leak",device="product",quantity="T",limits_W=[0,.00065],
           samples=[dict(wavelength_nm=400,angle_deg=0,polarization="s",power_W=.001)])
system = dict(id="new",source="synthetic",resolution_nm=.5,layer_radius_nm=[.25],
              export_table=True,stacks=[device],rows=[row])
study["systems"] = [system]
for bias, decision in ((0,"pass"),(15,"fail")):
    device["layer_errors_nm"][1] = [bias,bias+1]
    out = process_lots.solve(**study)
    assert out["retained"]==["2"] and out["status"]=="feasible"
    result = out["systems"][0]
    assert process_table.read(table=result["table"],rows=[row])["acceptance"]==decision
    lo,hi = result["channels"][0]["predicted_W"]
    print(decision,lo,hi)
    for u,x,y in product((-.25,0,.25),(-1,0,.5),(bias,bias+.5,bias+1)):
        # Contiguous equal-index layers reduce to a single film.
        airy = .001/(1+9/16*sin(4*pi*(150+2*u+x+y)/400)**2)
        assert lo<=airy<=hi

# Shared thickness + independent front and rear + index in two algorithms.
stack = dict(substrate_n=1.5,substrate_thickness_nm=1000,coherence=0,
             layers=[dict(layer,n=2)],back_layers=[dict(layer,n=1.4)])
device.update(stack=stack,index_errors=[None,dict(axis="index",delta_n=.01)])
ray = dict(angle_deg=25,wavelength_nm=600,polarization="p",weight=1)
target = dict(id="T",device="product",role="target",samples=[ray],limits=[0,1],quantity="T")
job = dict(task="processcover",source="synthetic",kind="synthetic",stacks=[device],
           min_pass=1,layer_radius_nm=[.25],resolution_nm=.5,rows=[target],
           error_axes=[dict(id="index",source="synthetic",resolution=1)])
for method in ("reflection","taylor"):
    device["method"] = method
    if method=="taylor":
        stack["back_layers"][0]["n"] = [1.4,.02]
        target.update(quantity="selected_A",layer_span=[1,2])
    result = solve(job)["result"]
    assert len(result["boxes"])==16
    for box in result["boxes"]:
        lo,hi = box["ranges"][0]
        for coords in product(*box["box"]):
            assert lo<=process_receiver._point(job,coords,set())["fractions"]["T"]<=hi
    assert process_receiver.solve(job=job,incident_W={"T":.001})["max_outside_fraction"]==0
