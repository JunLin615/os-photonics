"""Independent coherent s-polarized Fresnel recursion at held bin centers."""
from cmath import exp
import json
from math import pi, sqrt
import subprocess
import sys
from os_photonics import film_batch

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
out = json.loads(subprocess.check_output(cmd,input=subprocess.check_output(cmd+["--example","receiver_batch"])))["results"]
s = out["design"]
assert s["best"]["recipes"]=={"part":"pair"} and s["status"]=="classified"
assert s["combinations"][1]["report"]["counts"]["failed"]==2
assert s["combinations"][1]["report"]["failed"]["checks"]["part"]["receivers"]["pump"]["status"]=="fail"
print(s["minimum_cost"],s["best"]["thickness_nm"])
predictions = out["audit"]["predictions"]
assert set(predictions)=={"nominal","slow"}
for name,row in predictions.items():
    h,l,b = row["thickness_nm"]["part"]
    q = [sqrt(n*n-.5) for n in (1,1.8,sqrt(1.5),1.5,sqrt(1.5),1)]
    for key,w in [("pump",532),("signal",600)]:
        r = 0j
        for j,d in reversed(list(enumerate([0,h,l,500,b]))):
            f = (q[j]-q[j+1])/(q[j]+q[j+1])
            r = (f+r)/(1+f*r)*exp(4j*pi*q[j]*d/w)
        expected = .0005*(abs(r)**2 if key=="pump" else 1-abs(r)**2)
        lo,hi = row["optics"]["part"]["receivers"][key]["current_A"]
        assert lo<=expected<=hi
        print(name,key,expected,lo,hi)
job = film_batch.receiver_example()
p = job["products"]["part"]
del p["recipes"]["single"]
p["receivers"]["pump"]["limits_A"] = [0,.000196]
p["receivers"]["pump"]["bins"][0].update(range_nm=[520,540],max_intervals=1)
r = film_batch.select(**job)
assert r["status"]=="partial" and r["best"] is None and r["minimum_cost"][0]>0
