"""Independent cell power boxes, with one physical power driving both contacts."""
from pathlib import Path
from runpy import run_path
from os_photonics import order_process as process

case = run_path(str(Path(__file__).with_name("order_masks.py")))
report = case["report"]
powers = case["header"].strip()+",absorbed_W_error\n"+(
    "a,600,R,0,0,70,2e-19,1e-19\n"
    "a,600,T,0,0,70,3e-19,1e-19\n")
currents = case["currents"].splitlines()[0]+"\na,8e-20,0,9e-20,0\n"
job = dict(case["job"],powers_csv=powers,currents_csv=currents,anchors=case["anchors"][:2],drift=None)
# Equal split from R only. 1.4 = x times a power in [1,3] (1e-19 W).
def check(bounds,accepted=True,**options):
    result = process.masks(report,**dict(job,**options))
    print(result.get("weights"),result.get("reason"))
    if not bounds:
        assert result["reason"]=="inconsistent_masks" and "batch" not in result
        return
    assert sorted(x[1] for x in result["weights"])==sorted(bounds)
    replay = process.replay(report,**dict(case["request"],batches={"lot":result["batch"]},
                                          required=dict(sum_A=[0,2e-18])))
    assert replay["results"]["lot"]["accepted"]==(["glass"] if accepted else [])
check(["7/15","1"])
check(["7/30","1"],power_scale={"a":[.5,2]})
# Both signals can be reached separately, but equal splits require equal signals.
for scale in (None,{"a":[.5,2]}):
    check(None,currents_csv=currents.replace("9e-20","8e-20"),power_scale=scale)
# R sends to positive only. T is collected equally with weight (1-x).
# Negative .7 gives 2(1-x) >= .7, difference .6 gives 3x >= .6 and x <= .6.
job["anchors"]=case["anchors"][2:0:-1]
job["anchors"][1]["calibrations"][0]["R"][0]["collection"]=[1,0]
job["currents_csv"]=currents.replace("8e-20","1.4e-19")
# 1*(1-x) <= .7 also gives x>=.3.
check(["3/10","3/5"],accepted=False)  # Equal-split holdout rules out this detector.
