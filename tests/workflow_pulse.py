"""Installed synthetic material -> pulse and blank -> complex receiver."""
import json
import subprocess
import sys
from os_photonics import workflow, study

cmd = [sys.executable, "-BI", "-m", "os_photonics.workflow"]
job = json.loads(subprocess.check_output(cmd+["--pulse-example"]))
assert job == workflow.pulse_example()
out = json.loads(subprocess.check_output(cmd, input=json.dumps(job).encode()))
peak = out.pop("peak_spool_bytes")
assert out == workflow.solve(**dict(job, spool_bytes=None))
assert peak > 0 and out["status"] == "completed"
data = out["results"]
assert data["volume"]["glass"] > 0
assert [r["status"] for r in data["material"]["lines"]] == ["computed"]*2
for row in data["ratio"]["lines"]:
    assert row["unresolved"] is None
    assert abs(complex(*row["channels"]["x"]["amplitude"])-1) > 1e-6
print(peak,data["volume"],data["ratio"]["lines"])
job["spool_bytes"] = peak
saved = study.record(dict(utility="workflow",arguments=job), source="synthetic")
assert study.replay(saved, atol=0, rtol=0)["matches"]
batch = [dict(job, spool_bytes=peak-1),job]
lines = subprocess.check_output(cmd+["--jsonl"], input="\n".join(map(json.dumps,batch)), text=True)
a,b = map(json.loads, lines.splitlines())
assert not a["ok"] and "spool_bytes" in a["message"]
assert b["result"]["peak_spool_bytes"] == peak
