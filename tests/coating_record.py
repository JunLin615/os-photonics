import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from os_photonics import archive
from os_photonics.study import replay
from os_photonics.utilities import guide

job = guide("coating_record")["example"]
job["files"][0]["text"] = job["files"][0]["text"].replace("\n", "\r\n")
with tempfile.TemporaryDirectory() as directory:
    target = Path(directory)/"run.zip"
    request = dict(utility="coating_record", arguments=job)
    bad = dict(job, files=[dict(job["files"][0], path="no.csv")])
    manifest = archive.write(target, [dict(id="bad", request=dict(request, arguments=bad)),
                                      dict(id="lot", request=request, paths=[["checks"]])],
                             source="synthetic Airy")
    assert not manifest["entries"][0]["ok"] and manifest["entries"][1]["ok"]
    study = archive.read(target, "lot")
    assert replay(study, atol=0, rtol=0)["matches"]
    result = study["result"]
    assert result["sources"][0]["raw_sha256"] == hashlib.sha256(job["files"][0]["text"].encode()).hexdigest()
    assert [row["grades"]["holdout"] for row in result["checks"]] == ["pass", "fail"]
    assert all(row["status"] == "fail" for row in result["checks"])
    raw = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.coating_record"],
                                  input=json.dumps(job), text=True)
    assert json.loads(raw) == result
