"""Unknown split at every illuminated cell with a shared physical power per cell."""
from pathlib import Path
from runpy import run_path
from fractions import Fraction
from os_photonics import order_process as process

s = run_path(str(Path(__file__).with_name("order_split.py")))
job = s["job"]
for i,a in enumerate(job["anchors"]):
    a["calibrations"][0]["T"][0]["collection"]=[i,1-i]
def fit(steps,**opts):
    out = process.masks(s["report"],**dict(job,split_steps=steps,**opts))
    print(out.get("systems"),out.get("witness"),out.get("reason"))
    return out

# Net current (12,8) forces the same 60:40 split whatever the two powers.
def width(out):
    assert Fraction(out["witness"]["weights"][1])==Fraction(3,5)
    x = [Fraction(row[1]) for row in out["weights"]]
    print(min(x),max(x))
    assert min(x)<=Fraction(3,5)<=max(x)
    return max(x)-min(x)
assert fit(1)["reason"]=="no_verified_trajectory"
a,b = fit(4),fit(8)
assert width(b)<width(a)
assert fit(8,max_systems=b["systems"]-1)["reason"]=="system_budget"
# Reverse the second contact map. x=(12-B)/(20-2B) for rear power B in [4,8].
for i,a in enumerate(job["anchors"]):
    a["calibrations"][0]["T"][0]["collection"]=[1-i,i]
out = fit(4)
x = [Fraction(row[1]) for row in out["weights"]]
assert min(x)<=Fraction(2,3)<=Fraction(out["witness"]["weights"][1])<=max(x)==1
assert fit(3,power_scale={"a":[.1,.2]})["reason"]=="inconsistent_masks"
replay = process.replay(s["report"],**dict(s["case"]["request"],batches={"lot":out["batch"]},
                                           required=dict(sum_A=[0,2e-18])))
assert not replay["results"]["lot"]["accepted"]
