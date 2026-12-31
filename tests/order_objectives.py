"""Half-space partition and analyzer completeness for a supported finite patch."""
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
import os
import sys
import math
import json
import subprocess
from os_photonics import order_process as process

case = run_path(str(Path(__file__).with_name("order_substrate.py")))
objectives = dict(top=dict(side="upper",na=1),ordinary=dict(na=1),
                  high=dict(inner_na=1,na=1.5),x=dict(na=1.5,analyzer=[1,0,0]),
                  y=dict(na=1.5,analyzer=[-1,0,0]))
lines = [dict(case["line"],power_W=w) for w in (1e-12,2e-12)]
archive = process.patch(case["report"],**dict(case["job"],lines=lines,objectives=objectives))
row = archive["designs"]["spot"]["nominal"]
for line in row["lines"]:
    print(line["status"],line.get("selected_W"))
    assert line["status"]=="within_tolerance"
    for j,level in enumerate(line["levels"]):
        powers = {k:v[j] for k,v in line["selected_W"].items()}
        transmitted = powers["ordinary"]+powers["high"]
        assert powers["high"]>0
        assert math.isclose(transmitted,powers["x"]+powers["y"],rel_tol=1.e-5)
        assert math.isclose(transmitted+powers["top"],level["finite"]["scattering_W"],rel_tol=1.e-5)
p = row["lines"][0]["selected_W"]["high"]
channel = dict(dark_A=1.e-27,response=[dict(wavelength_nm=600,A_per_W=.5)]*2,
               window_A=[0,1.e-18],tolerance_A=1.e-18)
request = dict(source="synthetic collection",kind="synthetic",channels=dict(high=channel))
with TemporaryDirectory() as tmp:
    target = Path(tmp)/"patch.json"
    target.write_text(json.dumps(archive,allow_nan=False))
    def read():
        return json.loads(subprocess.check_output(
            [sys.executable,"-BI","-m","os_photonics.order_process","photocurrent",str(target)],
            env=dict(os.environ,PATH=tmp),input=json.dumps(request),text=True))["designs"]["spot"]
    result = read()
    r = result["scenarios"]["nominal"]["channels"]["high"]
    print(r)
    assert result["status"]=="pass"
    assert all(math.isclose(a,1.e-27+1.5*w) for a,w in zip(r["current_A"],p))
    channel["window_A"]=[0,1.e-27]
    assert read()["status"]=="fail"
    channel["tolerance_A"]=0
    assert read()["status"]=="unresolved"
