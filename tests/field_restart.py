import json
from math import sqrt
from pathlib import Path
import subprocess
import sys
import tempfile
from os_photonics import archive
from os_photonics.field_csv import solve
from os_photonics.utilities import guide

args = guide("field_coupler")["example"]
args["steps"] = [dict(gap_nm=0, save=True, stack=dict(layers=[], exit_n=1.5)),
                 dict(gap_nm=0, stack=dict(layers=[], exit_n=1))]
req = dict(utility="field_coupler", arguments=args)
script = Path(__file__).resolve().parents[1]/"examples"/"read_field.py"
with tempfile.TemporaryDirectory() as folder:
    path = Path(folder)/"arms.zip"
    archive.write(path, [dict(id="pair", request=req)], source="synthetic")
    cmd = [sys.executable, "-I", "-S", str(script), str(path), "pair", "--restart"]
    assert subprocess.run(cmd, capture_output=True).returncode != 0
    mid = json.loads(subprocess.check_output(cmd+["--port", "1", "--step", "0"]))
    assert mid["n"] == 1.5 and mid["origin_nm"] == [-50, 0]
    mid["steps"] = [dict(gap_nm=500/6)]
    assert abs(complex(*solve(**mid)["output"]["ex"][0][0])+sqrt(8)*.8) < 1e-12
    end = json.loads(subprocess.check_output(cmd+["--port", "1"]))
    assert end["n"] == 1
    dark = json.loads(subprocess.check_output(cmd+["--port", "0"]))
    assert solve(**dark)["output"]["diagnostics"]["incident"]["forward_W"] == 0
    dark["steps"] = args["steps"]
    stack = solve(**dark)["output"]["diagnostics"]["planes"][0]["stack"]
    assert stack["T"] is None and stack["transmitted_W"] == stack["reflected_W"] == 0
