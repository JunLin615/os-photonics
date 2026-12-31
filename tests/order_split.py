"""One illuminated cell changes collection direction in a fixed uncertain background."""
from pathlib import Path
from runpy import run_path
from copy import deepcopy
from os_photonics import order_process as process

case = run_path(str(Path(__file__).with_name("order_masks.py")))
report = case["report"]
anchors = [deepcopy(case["anchors"][2]) for _ in range(2)]
for i,anchor in enumerate(anchors):
    anchor["calibrations"][0]["R"][0]["collection"]=[i,1-i]
powers = case["header"].strip()+",absorbed_W_error\n"+(
    "a,600,R,0,0,70,1e-19,1e-19\n"
    "a,600,T,0,0,70,6e-20,2e-20\n")
currents = case["currents"].splitlines()[0]+"\na,1.3e-19,0,1e-19,0\n"
job = dict(case["job"],powers_csv=powers,currents_csv=currents,anchors=anchors,drift=None)

def check(expected,**options):
    out = process.masks(report,**dict(job,**options))
    print(out.get("weights"),out.get("reason"))
    if expected is None:
        assert out["reason"]=="inconsistent_masks" and "batch" not in out
        return
    assert sorted(x[1] for x in out["weights"])==sorted(expected)
    replay = process.replay(report,**dict(case["request"],batches={"lot":out["batch"]},
                                          required=dict(sum_A=[0,2e-18])))
    assert replay["results"]["lot"]["accepted"]==[]

# In 1e-20 A: x=(12-b)/(20-2b) for common background b in [2,4].
check(["5/8","2/3"])
# Replace b by b*monitor. Minimum occurs at b=2 and monitor=20/(20+4).
check(["31/50","1"],power_scale={"a":[.8,2]})
check(None,powers_csv=powers.replace("1e-19,1e-19","5e-20,5e-20"))
# Zero R power can explain equal currents for every split.
check(["0","1"],currents_csv=currents.replace("1.3e-19","4e-20").replace("1e-19","5e-20"))
# A rectangle with a nonzero area and powers bounded away from zero.
# x=(p-b)/(p+8-2b) increases with p and b.
check(["4/7","5/7"],currents_csv=currents.replace("1.3e-19,0","1.3e-19,2e-20"),
      powers_csv=powers.replace("1e-19,1e-19","1.5e-19,5e-20"))
