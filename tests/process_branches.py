"""All exits of a two-stage splitter, counted once even under a bilateral drive."""
from pathlib import Path
import runpy
import math
from os_photonics import process_table as pt, process_feedback

data = runpy.run_path(str(Path(__file__).with_name("process_routes.py")))
bundle,path = data["bundle"],dict(data["path"])
x,y,z = path.pop("steps")
def flip(step):
    name = step["channel"]
    return dict(step,channel=name[:-1]+("R" if name[-1]=="T" else "T"))
tree = [[x,y,z],[flip(x)],[x,flip(y)],[x,y,flip(z)]]
def check(branches):
    job = dict(path,branches=branches)
    return pt.trace(bundle=bundle,paths=[job])["cells"][0]
r = check(tree)
assert check(tree[::-1])["loads"]==r["loads"]==data["cell"]["loads"]
outputs = [o["power_W"] for o in r["outputs"]]
absorbed = [sum(row["layer_W"]) for row in r["loads"].values()]
print(outputs,absorbed)
assert math.isclose(sum(outputs+absorbed),.001,rel_tol=1e-13)
for bad in (tree+tree[:1],tree+[[x]],[[x],[y]],[[x],[dict(flip(x),turn_deg=20)]]):
    try:
        check(bad)
    except ValueError:
        continue
    raise AssertionError("ambiguous route")
laws = [dict(device=d,layer=i,max_rise_K=1) for d in "XY" for i in (0,1)]
rows = [dict(id=str(i),paths=[dict(path,steps=steps)],limits_W=[0,.001]) for i,steps in enumerate(tree)]
hot = process_feedback.solve(bundle=bundle,paths=[dict(path,branches=tree)],rows=rows,layers=laws,
        source="synthetic",response_K_W=[[1000*(i==j) for i in range(4)] for j in range(4)])
assert hot["status"]=="enclosed"
for value,(a,b) in zip(absorbed,hot["cells"][0]["history"][0]["image_K"][::2]):
    assert a<=1000*value<=b
