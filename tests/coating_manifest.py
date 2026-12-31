"""Exact acquisition replay and incremental screening with one shared meter."""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from os_photonics import archive
from os_photonics.coating_manifest import solve, supplement
from os_photonics.study import record, replay
from os_photonics.utilities import guide

job = guide("coating_manifest")["example"]
job["manifest"] = "\ufeff" + job["manifest"].replace("\n", "\r\n")
request = dict(utility="coating_manifest", arguments=job)
with tempfile.TemporaryDirectory() as root:
    path = Path(root) / "lot.zip"
    archive.write(path, [dict(id="lot", request=request, paths=[["pass_count"]])], source="synthetic")
    saved = archive.read(path, "lot")
assert saved["input"] == request
assert replay(saved, atol=0, rtol=0)["matches"]
report = saved["result"]
assert report["acquisitions"]["pending"] == {"C": ["c1"]}
assert report["pass_count"] == [1, 2]
assert json.loads(subprocess.check_output(
    [sys.executable, "-I", "-m", "os_photonics.coating_manifest"],
    input=json.dumps(job), text=True)) == report

a = job["spectra"]["a1"]
c = dict(a, text=a["text"].replace(",36,", ",35,"))
new = supplement(saved, spectra={"c1": c})
assert solve(**new["arguments"])["units"][2]["reason"] == "missing_detector_holdout"
exposure = job["exposure_files"][0].replace("A,pump,meter A", "C,pump,meter C")
new = supplement(saved, spectra={"c1": c}, exposure_files=[exposure])
updated = record(new, source="synthetic")
assert updated["result"]["pass_count"] == [2, 2]
assert updated["result"]["status"] == "pass"
assert saved["input"] == request
for bad in (dict(spectra={"a1": c}), dict(spectra={"z": c}),
            dict(exposure_files=job["exposure_files"])):
    try:
        supplement(saved, **bad)
    except ValueError:
        continue
    raise AssertionError(bad)

partial = dict(job, manifest=job["manifest"] + "C,c2\r\n", spectra=dict(job["spectra"], c1=a))
assert solve(**partial)["pass_count"] == [0, 2]
