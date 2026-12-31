"""Sliced thermal optics against explicit two-film fixed points."""
from pathlib import Path
import runpy
from os_photonics import process_feedback, process_film, process_table

case = runpy.run_path(str(Path(__file__).with_name("process_feedback.py")))
study,system,request = (case[key] for key in ("study","system","request"))
system["layer_radius_nm"] = []
for device in system["stacks"]:
    device["axes"][0] = None
args = dict(study=study,system_id="fresh",films=case["films"],enclose=True)
laws = []
for a,b in zip(case["laws"][::2],case["laws"][1::2]):
    laws.extend([a,dict(a,layer=1),dict(b,layer=2)])
columns = {d:dict(area_m2=1e-11,conductivity_W_mK=[1,1,2],contacts_K_W=[0,2000],
                  front_K_W=None,rear_K_W=1000,profile="uniform") for d in "XY"}
request.update(layers=laws,columns=columns,bundle=process_film.bind(**args))
fractions = {d:[[.4,.6],[1]] for d in "XY"}
hot = process_feedback.solve(**request,depth_fractions=fractions)
assert process_table.replay(bundle=hot["bundle"],rows=request["rows"])==hot["receiver"]
for device in system["stacks"]:
    first,last = device["stack"]["layers"]
    device["stack"]["layers"] = [dict(first,thickness_nm=d,bounds_nm=[d,d]) for d in (36,54)]+[last]
    device["axes"] = [None]*3
control = process_feedback.solve(**dict(request,bundle=process_film.bind(**args)))
assert control["cells"]==hot["cells"]
image = hot["cells"][0]["history"][-1]["image_K"]
print("K",image,hot["receiver"]["cells"][0]["channels"][0]["predicted_A"])
assert image[0][0]>image[1][1]>0
for bad in [dict(X=[[.4,.4],[1]]),dict(X=[[.4,.6],[1]],Z=[[1]]),dict(X=[[1]])]:
    try:
        process_feedback.solve(**request,depth_fractions=bad)
    except ValueError:
        continue
    raise AssertionError("invalid subdivision")

# Splitting the front coating moves the matched substrate and its heat.
case = runpy.run_path(str(Path(__file__).with_name("process_attenuation.py")))
request = case["request"]
laws = case["laws"]
request.update(layers=[laws[0]]+[dict(law,layer=i+1) for i,law in enumerate(laws)],
               response_K_W=[[1000*(i==j) for j in range(5)] for i in range(5)])
hot = process_feedback.solve(**request,depth_fractions={"part":[[.5,.5],[1],[1],[1]]})
for c,t in zip(hot["bundle"]["data"]["cells"],case["hot"]["cells"]):
    film, = c["films"]
    assert film["matched"][0]==film["substrate_index"]==3
    a,b = c["thermal_history"][-1]["image_K"][3]
    u,v = t["history"][-1]["image_K"][2]
    assert a<v and u<b
