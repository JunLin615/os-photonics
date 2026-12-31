"""Run against an installed wheel with python -I tests/archive.py."""
import json
import os
import tempfile
from pathlib import Path
from unittest.mock import patch
from zipfile import ZipFile

from os_photonics import archive, solve
from os_photonics.study import replay

x = solve({"task": "examples"})
with tempfile.TemporaryDirectory() as directory:
    target = Path(directory) / "batch.zip"
    rows = [
        dict(id="film", request=x["film"], paths=[["R"]]),
        "{", dict(id="bad", request={"task": "unknown"}),
        dict(id="film", request=x["waves"]),
        dict(id="missing", request=x["film"], paths=[["unknown"]]),
        dict(id="../场", request=x["waves"], paths=[["field", 0, 0]]),
    ]
    m = archive.write(target, iter(rows), source="synthetic")
    assert [e["ok"] for e in m["entries"]] == [True, False, False, False, False, True]
    try:
        archive.write(target, [], source="empty")
        raise AssertionError("overwrote archive")
    except FileExistsError:
        pass
    with patch.dict(os.environ, PATH=""):
        assert archive.index(target) == m
        case = archive.read(target, "../场")
        assert case["result"]["field"][0][0] == m["entries"][-1]["selected"][0]["value"]
        assert archive.read(target, "missing") == archive.read(target, "film")
    assert replay(case, atol=0, rtol=0)["matches"]
    broken = target.with_name("broken.zip")
    with ZipFile(broken, "w") as z:
        z.writestr("manifest.json", json.dumps(m))
        z.writestr("1.json", "{}")
    try:
        archive.read(broken, "film")
        raise AssertionError("digest ignored")
    except ValueError as exc:
        assert "digest" in str(exc)

    from os_photonics.utilities import guide
    def utility(name):
        return dict(id=name, request=dict(utility=name, arguments=guide(name)["example"]),
                    paths=[["status"]])

    with patch.dict(os.environ, PATH=""):
        target = target.with_name("pure.zip")
        result = archive.write(target, [rows[0], utility("delay_alias")], source="synthetic")
        assert [e["ok"] for e in result["entries"]] == [False, True]
        assert result["engine"]["node"] is None
        pure = archive.read(target, "delay_alias")
        assert replay(pure, atol=0, rtol=0)["matches"]

    target = target.with_name("mixed.zip")
    mixed = [utility("delay_alias"), dict(id="unknown", request=dict(utility="sys", arguments={})),
             dict(id="bad", request=dict(utility="touchstone", arguments={})),
             rows[0], utility("touchstone")]
    result = archive.write(target, mixed, source="synthetic")
    assert [e["ok"] for e in result["entries"]] == [True, False, False, True, True]
    assert result["entries"][-1]["selected"][0]["value"] == "partial"
    assert replay(archive.read(target, "touchstone"), atol=0, rtol=0)["matches"]

    # Failed solves are not skipped, missing summaries retain their records.
    first = Path(directory) / "batch.zip"
    reports = list(archive.replay(first, atol=0, rtol=0))
    assert [r["outcome"] for r in reports] == ["match"] + ["no_record"]*3 + ["match"]*2
    assert [r["ok"] for r in reports] == [e["ok"] for e in m["entries"]]
    assert next(archive.replay(broken, atol=0, rtol=0))["outcome"] == "error"
    rules = {"film": [dict(path=["R"], atol=1e-8, rtol=0)]}
    with patch("os_photonics.study.solve", return_value=dict(kind="calculation", result={"R":0})):
        assert next(archive.replay(first, atol=0, rtol=0))["outcome"] == "mismatch"
    with patch.dict(os.environ, PATH=""):
        reports = list(archive.replay(target, atol=0, rtol=0))
        assert reports[0]["ok"] and reports[3]["outcome"] == "error"
    rules["film"][0]["path"] = ["unknown"]
    reports = list(archive.replay(first, atol=0, rtol=0, tolerances=rules))
    assert reports[0]["outcome"] == "error" and reports[-1]["ok"]
