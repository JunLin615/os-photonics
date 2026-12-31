"""Coherent recoupling through two lossy process films against an Airy sum."""
from cmath import exp
from math import pi
from pathlib import Path
import runpy
from os_photonics import process_feedback, process_table as pt

case = runpy.run_path(str(Path(__file__).with_name("process_routes.py")))
bundle,airy = case["bundle"],case["airy"]
z = exp(.13j)
link = dict(amplitude=[z.real,z.imag],forward_deg=0,reverse_deg=0)
def path(output):
    return dict(power_W=.001,jones=[[1,0],[0,0]],
                steps=[dict(channel=d+".front.R",ray=case["ray"]) for d in "XY"],
                cavity=dict(output=output,links=[link]))
r,t = [pt.trace(bundle=bundle,paths=[path(o)])["cells"][0] for o in "RT"]
assert r["loads"]==t["loads"]
print(t,r["outputs"])
for dd in [-.02,0,.02]:
    a,b,_ = airy(2+.04j,80+dd)
    c,d,e = airy(1.4+.08j,80+dd)
    right = b/(1-a*c*z*z)
    left = right*c*z*z
    reflected = a+b*left
    transmitted = d*right*z
    values = [abs(reflected)**2,abs(transmitted)**2,
              1+abs(left)**2-abs(reflected)**2-abs(right)**2,abs(right)**2*e]
    assert abs(sum(values)-1)<1e-13
    terms = [(cell["outputs"][0]["power_W"],cell["outputs"][0]["range_W"]) for cell in (r,t)]
    terms.extend((v["layer_W"][0],v["layer_ranges_W"][0]) for v in t["loads"].values())
    for value,(center,(lo,hi)) in zip(values,terms):
        assert lo<=value*.001<=hi
        if not dd:
            assert abs(value*.001-center)<1e-17
rows = [dict(id=o,paths=[path(o)],limits_W=[0,.001]) for o in "RT"]
report = pt.replay(bundle=bundle,rows=rows)
for name,cell in enumerate((r,t)):
    assert report["cells"][0]["channels"][name]["predicted_W"]==cell["outputs"][0]["range_W"]
laws = [dict(device=name,layer=i,max_rise_K=1,dn_K_inv=1e-4) for name in "XY" for i in (0,1)]
request = dict(bundle=bundle,paths=[path("T")],rows=rows,layers=laws,source="synthetic",
               response_K_W=[[1000*(i==j) for i in range(4)] for j in range(4)])
hot = process_feedback.solve(**request)
assert hot["status"]=="enclosed"
print(hot["cells"][0]["history"][-1])
link.update(forward_deg=90,reverse_deg=-90)
rotated = pt.trace(bundle=bundle,paths=[path("T")])["cells"][0]
assert abs(rotated["outputs"][0]["power_W"]-t["outputs"][0]["power_W"])>1e-5
assert abs(sum(sum(v["layer_W"]) for v in rotated["loads"].values())+
           rotated["outputs"][0]["power_W"]+
           pt.trace(bundle=bundle,paths=[path("R")])["cells"][0]["outputs"][0]["power_W"]-.001)<1e-16

# A valid but wide thermal domain makes the inverse estimate inconclusive.
wide = [dict(law,dn_K_inv=.7) for law in laws]
uncertain = process_feedback.solve(**dict(request,layers=wide))
assert uncertain["status"]=="unresolved" and "bundle" not in uncertain
assert "inverse" in uncertain["cells"][0]["reason"]
