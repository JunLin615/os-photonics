"""Synthetic two-colour signed receiver and a joint infeasibility control."""
import json
import subprocess
import sys
from tempfile import TemporaryDirectory
from pathlib import Path

from os_photonics import archive, film_lots, workflow, project

cmd = [sys.executable, "-BI", "-m", "os_photonics.workflow"]
job = json.loads(subprocess.check_output(cmd+["--example", "contacts"]))
assert job == workflow.example("contacts")
with TemporaryDirectory() as tmp:
    filename = Path(tmp)/"trial.zip"
    case = dict(id="trial", request=dict(utility="workflow", arguments=job))
    manifest = archive.write(filename, [case], source="synthetic coated plate",
        project=dict(name="bench", revisions={"os-photonics":"a"*40}, packages=["os-optics"]))
    peer = manifest["project"]["peer_sources"]["os-optics"]
    assert peer["files"] > 0 and project.compare(manifest)["status"] == "same"
    peer["sha256"] = "0"*64
    assert project.compare(manifest)["changes"][0]["group"] == "peer_sources"
    saved = archive.read(filename, "trial")
    report = saved["result"]["results"]["study"]["report"]
    assert report["status"] == "conditional" and report["joint"]["system"]["check"] == "inside"
    for key in ("assembled", "late"):
        node = report["tables"][key]["comb_nodes"][0]
        plus, minus = [node["contacts"][k]["charge_C"][0] for k in ("plus","minus")]
        assert min(plus,minus)>1e-17
        assert node["charge_C"] == plus-minus
        print(key,plus,minus,report["bands"][key]["charge_C"])
    rules = [dict(path=["results","study","report","bands",key,"charge_C",0],
                  atol=0, rtol=0) for key in ("assembled","late")]
    check, = archive.replay(filename, atol=0, rtol=0, tolerances={"trial":rules})
    assert [v["delta"] for v in check["observables"]] == [0,0]
    assert check["ok"], check
    print("exact", check["compared_numbers"])

# One common unknown gain and offset. A repeated prediction cannot attain
# both ends of its range even though the marginal checks overlap.
job = film_lots.example()
job["lots"].pop("B")
job["lots"]["A"].update(axis=[["process", "batch", "scale", 0.]], knots=[-1., 1.])
job["records"] = [r for r in job["records"] if r.get("lot") == "A"]
job["records"][0]["interval_A"] = [0., 1.]
row = next(r for r in job["records"] if r["split"] == "system")
row["error_A"] = 0.
lo, hi = film_lots.solve(**job)["bands"][row["id"]]["interval_A"]
row["interval_A"] = [lo, lo+.25*(hi-lo)]
job["records"].append(dict(row,id="duplicate",interval_A=[hi-.25*(hi-lo),hi]))
answer = film_lots.solve(**job)
assert all(answer["bands"][k]["check"] == "overlap" for k in (row["id"],"duplicate"))
assert answer["joint"]["system"]["check"] == "outside"
assert not answer["joint"]["system"]["cells"]
print("incompatible",lo,hi)
