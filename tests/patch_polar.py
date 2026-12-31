"""Installed synthetic patch to archive, independent reader and direct solve."""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from os_photonics import archive, solve
from os_photonics.utilities import guide
from os_photonics.cubepolar import build

arguments = guide("cubepolar")["example"]
case = arguments["request"]
jones = [[.6,0],[0,.8]]
direct = solve(dict(case, jones=jones))["result"]["receivers"][0]
assert direct["status"] == "computed"
with tempfile.TemporaryDirectory() as folder:
    study = Path(folder)/"run.zip"
    request = dict(utility="cubepolar", arguments=arguments)
    archive.write(study, [dict(id="patch", request=request)], source=case["source"])
    packet = archive.read(study, "patch")["result"]
    assert packet["status"] == "computed" and packet["patch"] == case
    assert packet["basis_order"] == ["p", "s"]
    path = Path(folder)/"patch.json"
    path.write_text(json.dumps(packet), encoding="utf8")
    reader = Path(__file__).resolve().parents[1]/"os_photonics"/"cubepolar.py"
    run = subprocess.run([sys.executable, "-I", "-S", str(reader), str(path)],
                         input=json.dumps(dict(ensemble=[[1,*jones]])),
                         capture_output=True, text=True, check=True)
    replay = json.loads(run.stdout)
    for key in ("beat_W","mode_W","selected_W","collected_W"):
        assert abs(direct[key] - replay[key]) < 1e-28, key
    assert abs(complex(*direct["mode_sqrt_W"])-complex(*replay["mean_mode_sqrt_W"])) < 1e-20
assert build(dict(case,periods=[100,1]))["status"] == "over_budget"
for bad in [dict(case,jones=jones), dict(case,receivers=[]), dict(case,iterative={})]:
    try:
        build(bad)
    except ValueError:
        continue
    raise AssertionError(bad)
