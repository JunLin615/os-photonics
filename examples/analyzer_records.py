"""Synthetic raw exposures through an audited stationary analyzer comparison."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from os_photonics.analyzer_records import audit
from os_photonics.analyzer_state import compare

base = Path(__file__).parent
plan,cal,counts = [base/("analyzer_"+name) for name in ("plan.json","calibration.json","frames.csv")]
report = audit(plan,cal,counts)
assert report["status"]=="not_excluded" and not report["issues"]
assert report["dark_intersection"]=={"T":[6,6],"C":[9,9]}
assert report["sha256"]["counts"]==sha256(counts.read_bytes()).hexdigest()
assert report["records"][-1]["line"]==7 and report["records"][-1]["index"]==3
assert report["result"]==compare(**report["request"])
assert json.loads(subprocess.check_output(
    [sys.executable,"-I","-m","os_photonics.analyzer_records",plan,cal,counts]))==report

# Directly replay the synthetic Q,U,V = .5,.4,.3 and the joint witness.
witness = report["result"]["joint_witness"]
for state in [witness,dict(stokes_quv=[.5,.4,.3],T=dict(full=200,dark=6),C=dict(full=160,dark=9))]:
    for entry in report["records"]:
        raw = entry["raw"]
        if entry["split"]!="dark":
            axis = report["calibration"]["settings"][raw["setting"]]
            share = (1+sum(x*y for x,y in zip(axis,state["stokes_quv"])))/2
        for key in ("T","C"):
            power = 0 if entry["split"]=="dark" else share if key=="T" else 1-share
            expected = state[key]["full"]*power+state[key]["dark"]
            assert abs(int(raw[key])-expected)<=1+1e-10
print("Synthetic share from fit only",report["result"]["holdout"][0]["share"])

with TemporaryDirectory() as directory:
    changed = Path(directory)/"records.csv"
    raw = counts.read_text()
    def replay(*edits):
        amended = raw
        for old,new in edits:
            assert old in amended
            amended = amended.replace(old,new,1)
        changed.write_text(amended)
        return audit(plan,cal,changed)

    mismatch = replay(("136,65","204,11"))
    assert mismatch["status"]=="holdout_mismatch"
    assert mismatch["result"]["holdout"][0]["share"]==report["result"]["holdout"][0]["share"]
    assert mismatch["result"]["fit_witness"]==report["result"]["fit_witness"]
    assert replay(("dark,7,8","dark,9,8"))["status"]=="dark_mismatch"
    defects = replay(("scan-B,6000000","scan-A,05000000"),
                     ("136,65,false,false,true","255,,false,unknown,false"),
                     ("d1,background","d1,reference-8"),("dark,7,8,false","dark,7,8,true"))
    codes = {item["code"] for item in defects["issues"]}
    assert {"acquisition_leakage","reused_trigger","unsynchronized","clip_T","invalid_C",
            "unknown_saturation_C","calibration_reuse","saturated_T"}<=codes
    assert len(defects["records"])==6 and defects["result"] is None
    assert defects["records"][-1]["raw"]["C"]==""
    assert replay(("6000000","5999999"))["issues"][0]["code"]=="overlapping_exposures"
    assert replay(("circ,136","diag,136"))["issues"][0]["code"]=="setting"
    missing = replay(("d,scan-B","extra,scan-B"))
    assert missing["missing_ids"]==["d"] and missing["result"] is None
    other = Path(directory)/"cal.json"
    other.write_bytes(cal.read_bytes()+b" ")
    invalid = audit(plan,other,counts)
    assert invalid["result"] is None and invalid["issues"][0]["code"]=="calibration_digest"
    print("Retained defects",sorted(codes))
    # A repeated setting and digitized pair can be a real separate trial.
    # With independent triggers and acquisitions it is a warning only.
    second = Path(directory)/"repeat.json"
    spec = json.loads(plan.read_text())
    spec["records"]["d"]["setting"] = "p"
    second.write_text(json.dumps(spec))
    changed.write_text(raw.replace("circ,136,65","p,156,49"))
    repeat = audit(second,cal,changed)
    assert repeat["matching_readouts"]==[[4,7]] and repeat["status"]=="not_excluded"
