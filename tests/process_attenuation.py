"""Matched ray attenuation against the independent backside power kernel."""
from os_photonics import process_film, process_table, process_feedback, solve
from os_photonics.utilities import guide
from math import isclose

stack = dict(substrate_n=1.52,substrate_thickness_nm=120000,exit_n=1.13,coherence=1,
             alpha_power_m_inv=2000,layers=[dict(n=[2,.1],thickness_nm=75)],
             back_layers=[dict(n=[1.85,.06],thickness_nm=88)])
sample = dict(wavelength_nm=600,angle_deg=36)
launch = dict(power_W=.001,jones=[[1,0],[0,0]])
for pol in "sp":
    one = dict(launch,jones=launch["jones"][::1 if pol=="s" else -1])
    ref = solve(dict(stack,**sample,task="backside",polarization=pol,layer_absorption=True))["result"]
    result = process_film.solve(device="X",source="synthetic",stack=stack,samples=[dict(sample,launch=one)])
    load, = result["loads"]
    for value,key in zip(load["layer_W"],["front_A","substrate_A","back_A"]):
        assert isclose(value,.001*ref[key],rel_tol=1e-11)
    print(pol,load)
    assert max(map(abs,load["balance_W"]))<1e-15

study = guide("process_lots")["example"]
study["lots"][1]["readings"]["witness"]["value"] = .36
study["job"]["layer_radius_nm"] = [0]
stack["layers"].append(dict(material_id="H",thickness_nm=80))
for layer in stack["layers"]+stack["back_layers"]:
    layer["bounds_nm"] = [layer["thickness_nm"]]*2
device = dict(id="part",unit="A",stack=stack,axes=[None]*3,method="taylor",
              substrate_error=dict(axis="run",delta_nm=.1))
system = dict(id="fresh",source="synthetic",resolution_nm=.1,layer_radius_nm=[],
    export_table=True,export_process_boxes=True,stacks=[device],
    error_axes=[dict(id="run",source="synthetic",resolution=1)],
    rows=[dict(id="T",device="part",quantity="T",limits_W=[0,.001],
               samples=[dict(sample,polarization="s",power_W=.001)])])
study["systems"] = [system]
bilateral = dict(launch,jones=[[.5,0],[0,.5]],counter_jones=[[0,.5],[.5,0]],coherence=[.3,.4])
films = [dict(device="part",samples=[dict(sample,launch=bilateral)],heat_basis=True)]
bundle = process_film.bind(study=study,system_id="fresh",films=films,enclose=True)
path = dict(bilateral,steps=[dict(channel="part.front.T",ray=dict(sample,polarization="jones"))])
for cell,r in zip(bundle["data"]["cells"],process_table.trace(bundle=bundle,paths=[path])["cells"]):
    load, = cell["films"][0]["loads"]
    assert max(map(abs,load["balance_W"]))<1e-15
    for v,w in zip(load["layer_W"],r["loads"]["part"]["layer_W"]):
        assert isclose(v,w,abs_tol=1e-15)
laws = [dict(device="part",layer=i,max_rise_K=1,dn_K_inv=1e-5 if i==2 else 0) for i in range(4)]
request = dict(bundle=bundle,paths=[path],rows=[dict(id="T",limits_W=[0,.001],paths=[path])],
               layers=laws,source="synthetic",response_K_W=[[1000*(i==j) for i in range(4)] for j in range(4)])
hot = process_feedback.solve(**request)
print(hot.get("receiver"),hot["transfer"])
assert hot["acceptance"]=="pass"
for cell in hot["cells"]:
    a,b = cell["history"][-1]["image_K"][2]
    print("substrate K",a,b)
    assert .05<a<=b<.5
