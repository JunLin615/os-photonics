"""Independent Airy extrema, grouped two-face counting and partial budgets."""
from cmath import exp
import json
from math import pi
import subprocess
import sys
from os_photonics import film_grid, workflow

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
raw = subprocess.check_output(cmd+["--example","film_grid.solve"])
assert json.loads(raw) == workflow.example("film_grid.solve")
out = json.loads(subprocess.check_output(cmd,input=raw))["results"]
job = film_grid.example()
assert out == film_grid.solve(**job)
print(out["counts"],out["minimum_total_nm"],out["visited"])
assert any(leaf["count"]>1 and leaf["status"]=="pass" for leaf in out["leaves"])
assert any(leaf["reason"]=="disjoint" for leaf in out["leaves"])

# The single-layer phase stays strictly between zero and pi. Its
# only interior extremum is the quarter-wave minimum.
band = dict(job["bands"][0],angle_range_deg=[0,0])
job["bands"] = [band]
n = 1.5**.5
def airy(u):
    r = (1-n)/(1+n)
    z = exp(4j*pi*n*u)
    return abs(r*(1+z)/(1+r*r*z))**2

passed = [d for d in job["ticks_nm"]["AR"] if
          max(airy((d*.995-.1)/610),airy((d*1.005+.1)/590))<=.003]
for budget in (1,20,160):
    result = film_grid.solve(**dict(job,max_boxes=budget))
    seen = set()
    for leaf in result["leaves"]:
        i,j = leaf["indices"]["AR"]
        for d in job["ticks_nm"]["AR"][i:j+1]:
            assert d not in seen
            seen.add(d)
            if leaf["status"]!="unresolved":
                assert (d in passed)==(leaf["status"]=="pass")
    assert len(seen)==74
    a,b = result["feasible_count"]
    l,h = result["minimum_total_nm"]
    assert a<=len(passed)<=b and l<=min(passed) and (h is None or h>=min(passed))
    print(budget,len(passed),min(passed),a,b,l,h)

layer = dict(n=1.4,bounds_nm=[50,100])
plate = dict(substrate_n=1.5,substrate_thickness_nm=500,coherence=1.,
             layers=[layer,layer],back_layers=[layer])
spec = dict(job,stack=plate,groups=["a","b","a"],ticks_nm=dict(a=[40,60,80],b=[50,58,90]),
            bands=[dict(band,scale_range=[1.,1.],layer_errors_nm=[[0.,0.]]*2+[[-12.,0.]],
                        quantity="A",limits=[0,1])])
result = film_grid.solve(**spec)
assert result["feasible_count"]==[3,3] and result["minimum_total_nm"]==[210,210]
assert result["best"]["stack"]["back_layers"][0]["thickness_nm"]==80
spec.update(ticks_nm=dict(a=[40,60],b=[58,90]))
result = film_grid.solve(**spec)
assert result["minimum_total_nm"]==[None,None] and result["best"] is None
