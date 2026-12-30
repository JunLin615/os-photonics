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
