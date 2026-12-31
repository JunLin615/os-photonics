"""Joint power and time-invariant split calibration with two illuminated cells."""
from pathlib import Path
from runpy import run_path
from fractions import Fraction
from os_photonics import order_process as process

s = run_path(str(Path(__file__).with_name("order_split.py")))
report,job = s["report"],s["job"]
left,right = job["anchors"]
for i,a in enumerate((left,right)):
    a["calibrations"][0]["T"][0]["collection"]=[i,1-i]

def fit(**options):
    return process.masks(report,**dict(job,**options))

job.update(split_steps=4,anchors=[left],alternatives=[[right]],fixed_steps=8,
           power_scale={"a":[.8,2]})
out = fit()
print(out.get("witness"),out.get("parameter_cover"),out.get("systems"))
# A common monitor and both cell powers cancel. Positive fraction = 12/(12+8).
assert out["witness"]==dict(parameter="3/5",weights=["2/5","3/5"])
assert any(Fraction(a)<=Fraction(3,5)<=Fraction(b) for a,b in out["parameter_cover"])
assert out["systems"]==128 and out["power_boxes"]==16 and out["bounds"]=="outer"
assert fit(max_systems=127)["reason"]=="system_budget"
replay = process.replay(report,**dict(s["case"]["request"],batches={"lot":out["batch"]},
                                      required=dict(sum_A=[0,2e-18])))
assert not replay["results"]["lot"]["accepted"]

# Same family at both ends. The second exposure demands a different split.
job.update(split_steps=2,drift=dict(at=.5,max_change=[1]),power_scale=None,
           powers_csv=job["powers_csv"]+"b,600,R,0,0,70,1e-19,1e-19\nb,600,T,0,0,70,6e-20,2e-20\n",
           currents_csv=job["currents_csv"].splitlines()[0]+",time\na,1.3e-19,0,1e-19,0,0\nb,9e-20,0,1.4e-19,0,1\n")
bad = fit()
print(bad.get("reason"),bad.get("parameter_cover"))
assert bad["reason"]=="no_verified_trajectory" and "batch" not in bad
assert fit(split_steps=4,fixed_steps=16)["reason"]=="inconsistent_masks"

# Discrete choices keep separate evidence. The all-negative choice is excluded.
out = process.masks(report,**dict(s["job"],anchors=[left,right],alternatives=[[],[left]],
                                  fixed_choices={"both":[0,0],"negative":[0,1]},
                                  split_steps=4,fixed_steps=None,drift=None,
                                  powers_csv=s["powers"],currents_csv=s["currents"]))
assert set(out["choice"])=={"both"} and out["excluded"]==["negative"]
assert out["choice_evidence"]["both"]["witness"]["weights"]==["2/5","3/5"]
