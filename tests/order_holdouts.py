"""Freeze finite process screening before independent aperture comparisons."""
from pathlib import Path
from runpy import run_path
from os_photonics import order_process as op

case = run_path(str(Path(__file__).with_name("order_finite_box.py")))
channel,contrast = case["channel"],case["contrast"]
channel["standards_csv"]=case["csv"]
contrast["window_A"]=[-1e-26,-2e-27]
archive = case["original"]
csv = """design,scenario,group,name,observed_A,tolerance_A,kind,source
spot,nominal,channels,x,2e-26,2e-26,synthetic,x reference
spot,-1,channels,y,3e-26,2e-26,synthetic,y reference
"""
def read(extra):
    out = op.photocurrent(archive,channels=dict(x=channel,y=channel),contrasts=dict(Q=contrast),
                          source="synthetic switch",kind="synthetic",envelopes=case["models"],
                          holdouts_csv=csv+extra)
    assert out["accepted"]==["spot"]
    v = out["validation"]["spot"]
    print(v["status"],v["missing"])
    assert out["accepted_with_holdouts"]==(["spot"] if v["status"]=="pass" else [])
    return v
assert read("")["missing"]==[["contrasts","Q"]]
q = "spot,1,contrasts,Q,-5e-27,3e-27,synthetic,Q reference\n"
assert read(q)["status"]=="pass"
assert read(q.replace("3e-27","1e-27"))["status"]=="unresolved"
assert read(q+q.replace("-5e-27","5e-27"))["status"]=="fail"
