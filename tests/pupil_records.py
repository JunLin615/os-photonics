"""Installed raw pair replay, #7 comment 8224558523."""
import json
from pathlib import Path
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory

from os_photonics.pupil_joint import compare
from os_photonics.pupil_records import audit

folder = Path(__file__).resolve().parents[1]/"examples"/"pupil_counts"
plan,cal,csv = (folder/key for key in ("plan.json","calibration.json","frames.csv"))
report = audit(plan,cal,csv)
assert report==json.loads(check_output([sys.executable,"-I","-m","os_photonics.pupil_records",plan,cal,csv]))
assert report["status"]=="not_excluded" and not report["issues"]
result = report["result"]
assert compare(**report["request"])==result
assert len(report["records"])==8
assert result["holdout"][1]["share"]==[.5,.5]
a,b = result["holdout"][0]["ratio"]
assert a<=.98*.001+.02*.5<=b
a,b = result["band_fractions"][1]
assert a<=.02<=b
print("Outside",a,b)

with TemporaryDirectory() as directory:
    path = Path(directory)/"altered"
    def edit(*changes):
        text = csv.read_text()
        for before,after in changes:
            assert before in text
            text = text.replace(before,after,1)
        path.write_text(text)
        return audit(plan,cal,path)
    bad = edit(("110100,10000500,20000000","210100,10000500,20000000"))
    assert bad["status"]=="holdout_mismatch"
    assert bad["result"]["fit_vertices"]==result["fit_vertices"]
    assert bad["result"]["holdout"]==result["holdout"]
    defects = edit(("main0,main0,","main0,bench-A,"),("main1d,main1,","main1d,monitor0,"),
                   ("500300,500500,0,0","20000000,,0,1"),("1000000,1000000,false,false","1000001,1000000,false,unknown"),
                   ("monitor1d,monitor1,monitor,red,trigger A,true","monitor1d,monitor1,monitor,red,trigger B,false"),
                   ("21000000,21000000","20999999,20999999"))
    assert defects["result"] is None and len(defects["records"])==8
    codes = {x["code"] for x in defects["issues"]}
    assert {"invalid_acquisition","split_leakage","invalid_C","clip_T","saturation_C","unsynchronized",
            "duration_T","blocked","clock","overlap"}<=codes
    print("Reported",sorted(codes))
    missing = edit(("main1d,main1,","main0d,main1,"))
    assert missing["missing_ids"]==["main1d"] and missing["result"] is None
    path.write_bytes(cal.read_bytes()+b" ")
    assert audit(plan,path,csv)["issues"][0]["code"]=="calibration_digest"
    def rejected(fn):
        try:
            fn()
        except ValueError:
            return
        raise AssertionError("invalid input accepted")
    path.write_text(plan.read_text().replace('"main1d"','"main0d"'))
    rejected(lambda:audit(path,cal,csv))
    rejected(lambda:edit(("start_T_ns","start_C_ns")))
    rejected(lambda:edit(("main0,main0,","main0,")))
    path.write_text(plan.read_text().replace('"stable_dark": true','"stable_dark": false'))
    assert audit(path,cal,csv)["issues"][0]["code"]=="stable_dark"

# Calibration-bound drift is passed through on the two-instrument path.
from hashlib import sha256
with TemporaryDirectory() as directory:
    metadata = json.loads(cal.read_bytes())
    schedule = json.loads(plan.read_bytes())
    metadata["drift"] = dict(source="synthetic",coordinate=[0,0],main={"main0":1,"main1":-1},
                             guard={"monitor0":-1,"monitor1":1})
    source,task = [Path(directory)/name for name in ("calibration.json","plan.json")]
    source.write_text(json.dumps(metadata))
    schedule["calibration_sha256"] = sha256(source.read_bytes()).hexdigest()
    task.write_text(json.dumps(schedule))
    fixed = audit(task,source,csv)
    assert fixed["request"]["drift"]==metadata["drift"] and fixed["result"]["trial_drift"]=="0"
    assert fixed["result"]["holdout"]==result["holdout"]
