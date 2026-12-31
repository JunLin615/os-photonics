"""Replay a coupled record and read both thermal and optical fields without packages."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from os_photonics import archive
from os_photonics.utilities import guide

root = Path(__file__).resolve().parents[1]
case = guide("hybrid_loop")["example"]
case["settings"]["save_previous_grid"] = True
short = dict(case,settings=dict(case["settings"],max_steps=1))
with TemporaryDirectory() as folder:
    path = Path(folder)/"loop.zip"
    rows = [dict(id=name,request=dict(utility="hybrid_loop",arguments=q),paths=[["status"]])
            for name,q in [("hot",case),("short",short)]]
    m = archive.write(path,rows,source="synthetic clamped square")
    assert [e["status"] for e in m["entries"]]==["converged","unresolved"]
    command = [sys.executable,"-I","-S",str(root/"examples/read_guide_loop.py"),str(path)]
    r = json.loads(subprocess.check_output(command+["hot"]))
    assert len(r["mechanical"]["stress_Pa"])==6 and len(r["temperature_K"])==4
    audit = json.loads(subprocess.check_output(command+["hot","--audit"]))
    assert audit["residual_K"]==r["residual"]["residual_K"]<=audit["tolerance_K"]
    assert abs(audit["generation_minus_bath_W"])<1e-14
    print(audit)
    failed = subprocess.run(command+["short"],capture_output=True)
    assert failed.returncode and b"unresolved" in failed.stderr
    raw = subprocess.check_output([sys.executable,"-I","-S",str(root/"os_photonics/port_receiver.py"),
                                   "--heat-fraction","0.5"],input=json.dumps(dict(r["drive"],report=r["report"])),text=True)
    assert json.loads(raw)==r["power"]
    for item in archive.replay(path,atol=0,rtol=0):
        assert item["ok"],item
        print(item["id"],item["compared_numbers"])
