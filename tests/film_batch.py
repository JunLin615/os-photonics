"""Synthetic chamber. Independently count legal shared masks and check drift."""
import json
import subprocess
import sys
from math import isclose
from os_photonics import film_batch

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
out = json.loads(subprocess.check_output(cmd,input=subprocess.check_output(cmd+["--example","batch_coating"])))["results"]
job = film_batch.example()
assert out==film_batch.solve(**job)
# All three L targets precede H. Two orders on part, 3 slots or 2
# co-runs for L witness. H targets have two orders or one shared shot.
assert out["counts"]["passed"]==2*(3+2)*3
assert out["minimum_cost"]==[6+2*4+2.2+2+.25+.1*21]*2
best = out["best"]
assert best["finish_s"]==21
assert [r["material"] for r in best["runs"]]==["L","L","H"]
assert isclose(best["thickness_nm"]["part"][0],60+10*.001*(21**2-15**2)/2)
single = film_batch.solve(**dict(job,capacity=1))
assert single["counts"]["passed"]==2*3*2 and single["minimum_cost"]==[27.95]*2
short = film_batch.solve(**dict(job,max_states=1))
assert short["status"]=="partial" and short["minimum_cost"]==[6,None]
print(out["counts"],out["minimum_cost"],single["minimum_cost"],best["thickness_nm"])
job["plates"]["part"]["deadline_s"]=20
blocked = film_batch.solve(**job)
assert blocked["status"]=="classified" and blocked["minimum_cost"]==[None,None]
del job["plates"]["part"]
q = job["plates"]["witness"]
q["front"]=[["L",120]]
q["bands"][0].update(limits=[0,.0001],range_nm=[589,590])
job["catalog"]["L"]["drift_per_s"]=0
assert film_batch.solve(**job)["best"]
job["catalog"]["L"]["drift_per_s"]=.02
bad = film_batch.solve(**job)
print(bad["failed"]["checks"]["witness"]["leaves"])
assert bad["best"] is None
assert bad["failed"]["checks"]["witness"]["leaves"][0]["reason"]=="optical_witness"
