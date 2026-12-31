"""Partial round-trip coherence with shared phase across repeated visits."""
from cmath import exp
from math import asin, degrees, pi, sin, radians, sqrt
from pathlib import Path
import runpy
import json
import subprocess
import sys
from os_photonics import process_table as pt, process_feedback, process_film, solve

case = runpy.run_path(str(Path(__file__).with_name("process_attenuation.py")))
study,stack,films = (case[key] for key in ("study","stack","films"))
stack.update(coherence=.4,substrate_thickness_nm=119960)
phases = [dict(weight=7,one_way_rad=dict(part=0)),dict(weight=3,one_way_rad=dict(part=pi/2))]
args = dict(study=study,system_id="fresh",films=films,enclose=True,phase_states=phases)
bundle = process_film.bind(**args)
path = case["path"]
twice = dict(case["launch"],steps=path["steps"]*2)
rows = [dict(id="out",paths=[twice],limits_W=[0,.001])]
report = pt.replay(bundle=bundle,rows=rows)
assert report["acceptance"]=="pass"
trace = pt.trace(bundle=bundle,paths=[twice])
# Independent two-face scattering coefficients with different reference media.
sample = case["sample"]
h = sin(radians(sample["angle_deg"]))
n = stack["substrate_n"]
q = sqrt(n*n-h*h)
a,b = solve([dict(sample,task="filmports",polarization="s",substrate_n=n,
                  layers=[dict(n=[2,.1],thickness_nm=75),dict(n=2,thickness_nm=80)]),
             dict(sample,task="filmports",polarization="s",substrate_n=1.13,
                  incident_n=n,angle_deg=degrees(asin(h/n)),layers=[dict(n=[1.85,.06],thickness_nm=88)])])
front,back = a["result"]["S"],b["result"]["S"]
def expected(z,offset):
    d = 119960+.1*z
    prop = exp(2j*pi*d*q/600+1j*offset-1e-6*d*n/q)
    t = complex(*front[1][0])*complex(*back[1][0])*prop
    t /= 1-complex(*front[1][1])*complex(*back[0][0])*prop**2
    return abs(t)**2

for cell,entry in zip(trace["cells"],report["cells"]):
    z = entry["point"][1]
    x,y = expected(z,0),expected(z,pi/2)
    expected_W = .001*(.7*x*x+.3*y*y)
    io = cell["outputs"][0]
    print("W",expected_W,io)
    assert abs(expected_W-io["power_W"])<1e-15
    assert abs(expected_W-.001*(.7*x+.3*y)**2)>1e-7
    lo,hi = entry["channels"][0]["predicted_W"]
    for edge in (z-.5,z+.5):
        assert lo<.001*(.7*expected(edge,0)**2+.3*expected(edge,pi/2)**2)<hi
request = dict(case["request"],bundle=bundle,rows=rows)
hot = process_feedback.solve(**request)
assert hot["acceptance"]=="pass"
loads = pt.reheat(bundle=hot["bundle"],illuminations=[dict(device="part",sample_index=0,launch=case["bilateral"])])
for cell,item in zip(hot["cells"],loads["cells"]):
    lo,hi = cell["history"][-1]["image_K"][2]
    assert lo<=1000*item["loads"]["part"]["layer_W"][2]<=hi
    print("K",lo,hi)
offline = subprocess.check_output([sys.executable,"-IS",pt.__file__],
        input=json.dumps(dict(bundle=hot["bundle"],rows=rows)),text=True)
assert json.loads(offline)==hot["receiver"]
for bad in [dict(max_samples=35),dict(phase_states=phases[:1])]:
    try:
        process_film.bind(**dict(args,**bad))
    except ValueError:
        continue
    raise AssertionError("unchecked phase model or budget")
