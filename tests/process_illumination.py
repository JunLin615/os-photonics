"""Power migrates between two spots. Check the nonlinear steady state inside the hull."""
from pathlib import Path
import runpy,json,sys,subprocess
from os_photonics import process_feedback,process_table

d = runpy.run_path(str(Path(__file__).with_name("process_feedback.py")))
paths = [[dict(d["path"],steps=[step])] for step in d["path"]["steps"]]
def receivers(limits):
    return [[dict(id="sensor",limits_A=limits,paths=[dict(v[0],port="+",responsivity_A_W=.7)])]
            for v in paths]
rows = receivers([0,.001])
job = dict(bundle=d["bundle"],layers=d["laws"],illumination_vertices=paths,
           response_K_W=d["matrix"],source="synthetic",steps=6,rows=rows)
out = process_feedback.solve(**job)
assert out["acceptance"]=="pass"
r = json.loads(subprocess.check_output([sys.executable,"-IS",process_table.__file__],
    input=json.dumps(dict(bundle=out["bundle"],mixture_rows=rows)).encode()))
assert r==out["receiver"] and r["thermal_state"]=="illumination_hull"
lo,hi = r["cells"][0]["channels"][0]["predicted_A"]
print(lo,hi)
for i in range(41):
    w = i/40
    x = y = 0
    for _ in range(30):
        t,a = d["airy"](.04,x)
        u,b = d["airy"](.08,y)
        x,y = 30*w*a+5*(1-w)*b,5*w*a+20*(1-w)*b
    current = .0007*(w*t+(1-w)*u)
    assert lo<=current<=hi
    for j,v in [(0,x),(2,y)]:
        l,h = out["cells"][0]["history"][-1]["image_K"][j]
        assert l<=v<=h
    if i==20:
        mid = current
mixed = process_table.mixture(bundle=out["bundle"],rows=receivers([mid-1e-8,mid+1e-8]))
assert all(v["acceptance"]=="fail" for v in mixed["vertices"])
assert mixed["acceptance"]=="unresolved"
# A later sweep edited the study before this test. The first cold export and
# the hot result should remain readable when the caller edits its next job.
paths[0][0]["power_W"] *= 2
d["laws"][0]["max_rise_K"] = 1
assert process_table.mixture(bundle=out["bundle"],rows=rows)==r
