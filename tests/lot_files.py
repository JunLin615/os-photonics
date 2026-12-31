"""Replay a coating folder after it is gone, then add a later independent file."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

from os_photonics import archive
from os_photonics.lot_files import prepare, write
from os_photonics.study import replay
from os_photonics.utilities import guide

with tempfile.TemporaryDirectory() as root:
    base = Path(root)
    first = base / "first.zip"
    second = base / "second.zip"
    with tempfile.TemporaryDirectory(dir=root) as source:
        folder = Path(source)
        job = guide("coating_manifest")["example"]
        original = b"\xef\xbb\xbf" + job["manifest"].replace("\n", "\r\n").encode()
        (folder / "roster.csv").write_bytes(original)
        job["manifest"] = dict(csv_file="roster.csv")
        a = job["spectra"]["a1"]
        (folder / "a.csv").write_bytes(a["text"].encode())
        a["text"] = dict(csv_file="a.csv")
        path = folder / "plan.json"
        path.write_text(json.dumps(job))
        assert write(path, first, source="synthetic")["ok"]
        (base / "outside.csv").write_text("outside")
        for invalid in ['{"manifest":{"csv_file":"../outside.csv"}}', '{"C":1,"C":2}']:
            path.write_text(invalid)
            try:
                prepare(path)
            except ValueError:
                continue
            raise AssertionError(invalid)
    saved = archive.read(first, "lot")
    assert saved["input"]["arguments"]["manifest"].encode() == original
    assert replay(saved, atol=0, rtol=0)["matches"]
    a = saved["input"]["arguments"]["spectra"]["a1"]
    (base / "c.csv").write_text(a["text"].replace(",36,", ",35,"))
    (base / "held.csv").write_text(job["exposure_files"][0].replace("A,pump,meter A", "C,pump,meter C"))
    extra = dict(spectra={"c1":dict(a, text=dict(csv_file="c.csv"))},
                 exposure_files=[dict(csv_file="held.csv")])
    plan = base / "extra.json"
    plan.write_text(json.dumps(extra))
    output = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.lot_files",
                                      plan, second, "--previous", first, "--source", "synthetic"])
    assert json.loads(output)["status"] == "pass"
    assert archive.read(second, "lot")["result"]["pass_count"] == [2,2]
    assert archive.read(first, "lot") == saved
