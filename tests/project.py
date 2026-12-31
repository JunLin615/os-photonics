"""Installed project archive and replay preflight."""
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

from os_photonics import archive, project
from os_photonics.utilities import guide

with TemporaryDirectory() as folder:
    info = Path(folder)/"project.json"
    filename = Path(folder)/"cases.zip"
    case = dict(id="open", request=dict(utility="open_path", arguments=guide("open_path")["example"]))
    info.write_text(json.dumps(dict(name="synthetic", revisions={"os-photonics":"a"*40},
                                    packages=["absent-demo-package"])))
    cmd = [sys.executable,"-I","-m","os_photonics.archive"]
    with patch.dict(os.environ, OMP_NUM_THREADS="1", PRIVATE_EXAMPLE="do-not-save"):
        data = subprocess.check_output(cmd+["run",filename,"--source","synthetic","--project",info],
                                       input=json.dumps(case),text=True)
        assert "do-not-save" not in data
        manifest = archive.index(filename)
        assert manifest == json.loads(data)
        assert manifest["project"]["distributions"]["absent-demo-package"] is None
        assert json.loads(subprocess.check_output(cmd+["environment",filename]))["status"] == "same"
        assert next(archive.replay(filename,atol=0,rtol=0))["ok"]
    with patch.dict(os.environ, OMP_NUM_THREADS="2"):
        report = project.compare(manifest)
        assert report["changes"] == [dict(group="threads",key="OMP_NUM_THREADS",saved="1",current="2")]
        assert subprocess.run(cmd+["environment",filename],stdout=subprocess.PIPE).returncode == 1
    assert project.compare({}) == {"status":"unrecorded"}

    native = project.capture(**json.loads(info.read_text()),native=True)
    note = dict(manifest,project=native)
    assert native["native"]["package:absent-demo-package"] is None
    assert project.compare(note)["status"] == "same"
    for lib in native["native"]["package:numpy"] or []:
        assert "/" not in lib["file"] and len(lib["sha256"]) == 64
    native["native"]["abi"] = "synthetic change"
    changes = project.compare(note)["changes"]
    assert len(changes) == 1 and changes[0]["group"] == "native"
