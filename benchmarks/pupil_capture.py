"""Four synchronized instrument logs with blocked exposures, #7 comment 8225946379."""
from copy import deepcopy
from hashlib import sha256
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import numpy as np
from os_photonics.pupil_records import audit
from pupil_family import data,generate,detector
from pupil_transfer import save


def fixture():
    case = generate(np.random.default_rng(7527),.004,32,detector)[0]
    spec = case["spectrometer"]
    del spec["photon_anchor_nm"]
    spec["source_interval_nm"] = [531.5,532.5]
    case.update(marker=data(.25,1e7,7591)[0],marker_minus_center_nm=[1.995,2.005],independent_marker=True)
    return case


def faults(plan,cal,csv,folder):
    bad_plan,bad_cal,bad_csv = [folder/name for name in ("bad-plan","bad-cal","bad-csv")]
    schedule = json.loads(plan.read_bytes())
    metadata = json.loads(cal.read_bytes())
    text = csv.read_text()
    def check(report,key):
        assert report["result"] is None and key in {x["code"] for x in report["issues"]}
        print("Flag",key)
    bad_csv.write_text(text.replace("marker,line0,clock1,true","marker,line0,other,true"))
    check(audit(plan,cal,bad_csv),"clock")
    bad_csv.write_text("".join(row for row in text.splitlines(True) if not row.startswith("offline0,")))
    check(audit(plan,cal,bad_csv),"missing")
    bad_csv.write_text(text.replace("line2,line2,marker","line2,line0,marker"))
    check(audit(plan,cal,bad_csv),"split_leakage")
    bad_plan.write_text(json.dumps(dict(schedule,independent_marker=False)))
    check(audit(bad_plan,cal,csv),"independent_marker")
    bad_cal.write_bytes(cal.read_bytes()+b" ")
    check(audit(plan,bad_cal,csv),"calibration_digest")
    for change in ("inject","duplicate"):
        info = deepcopy(metadata)
        marker = info["instruments"]["marker"]
        if change=="inject":
            marker["settings"]["line0"]["T"] = 100
        else:
            marker["name"] = "guard"
        bad_cal.write_text(json.dumps(info))
        bad_plan.write_text(json.dumps(dict(schedule,calibration_sha256=sha256(bad_cal.read_bytes()).hexdigest())))
        try:
            audit(bad_plan,bad_cal,csv)
        except ValueError as error:
            print(change,error)
        else:
            raise AssertionError(change)


if __name__=="__main__":
    with TemporaryDirectory() as tmp:
        case = fixture()
        folder = Path(sys.argv[1]) if len(sys.argv)>1 else Path(tmp)/"four"
        paths = save(folder,case)
        faults(*paths,Path(tmp))
        report = audit(*paths)
        assert report["request"]==case and report["entry"]=="marker_solve"
        result = report["result"]
        print(len(report["records"]),report["status"],result["residual_W"])
        assert result["status"]=="below" and result["joint_witness"]["second_fraction"]
        assert np.max(np.abs(np.array(result["residual_W"])-[-.008651199898862589,-.0025747623612318417]))<1e-12
