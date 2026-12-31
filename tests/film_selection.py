"""Frozen schedule and independent blind check. Synthetic, no peer installs."""
import json
import subprocess
import sys
from copy import deepcopy
from math import isclose
from os_photonics import film_batch, workflow

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
raw = subprocess.check_output(cmd+["--example","witness_batch"])
job = json.loads(raw)
result = json.loads(subprocess.check_output(cmd,input=raw))["results"]
assert result==workflow.solve(**job)["results"]
s,a = result["design"],result["audit"]
print(s["minimum_cost"],s["visited"],a["training"])
assert s["status"]=="classified" and s["minimum_cost"]==[4+2+.05*150+.25+1.6]*2
assert [r["report"]["counts"]["passed"] for r in s["combinations"]]==[2,2]
assert set(a["predictions"])=={"nominal","slow"}
assert a["predictions"]["nominal"]["all_blind_match"]
assert not a["predictions"]["slow"]["all_blind_match"]
assert isclose(a["predictions"]["nominal"]["blind"]["finished"]["predicted_nm"],
               150+.005*(6**2+16**2-7**2))
obs = job["steps"][1]["arguments"]["observations"]
obs[-1]["reading_nm"] = [0,0]
b = workflow.solve(**job)["results"]["audit"]
assert b["training"]==a["training"] and b["predictions"].keys()==a["predictions"].keys()
assert all(not p["all_blind_match"] for p in b["predictions"].values())
obs[-1]["role"] = "witness"
try:
    workflow.solve(**job)
except ValueError:
    pass
else:
    raise AssertionError("blind plate trained the meter")

case = film_batch.selection_example()
case["chamber"]["max_states"] = 1
short = film_batch.select(**case)
assert short["unvisited_combinations"]==1 and short["minimum_cost"]==[0,None]
case["chamber"].update(max_states=500,capacity=1)
assert film_batch.select(**case)["best"] is None
case["chamber"]["capacity"] = 2
case["witnesses"] = {}
p = case["products"]["part"]
p["recipes"] = dict(cheap=dict(front=[["H",60]],back=[]),
                    shared=dict(front=[["L",60]],back=[]))
assert film_batch.select(**case)["best"]["recipes"]=={"part":"cheap"}
q = deepcopy(p)
del q["recipes"]["cheap"]
case["products"]["second"] = q
s = film_batch.select(**case)
assert s["best"]["recipes"]==dict(part="shared",second="shared")
assert s["minimum_cost"]==[4+1+.05*60+.6]*2
print(s["best"]["recipes"],s["minimum_cost"])
