"""Read the exported shortlist in a separate interpreter with no installed packages."""
import json
from pathlib import Path
from runpy import run_path
import subprocess
import sys
from tempfile import TemporaryDirectory
from os_photonics import order_process, order_meter

inputs = run_path(str(Path(__file__).resolve().parents[1]/"examples/grating_process.py"))["inputs"]()
report = order_process.solve(**inputs)
channel = dict(source="synthetic detector",kind="synthetic",dark_A=[0,1e-6],
               required_A=[0,.001],receiver=inputs["requirements"][0]["receiver"],
               response=[dict(wavelength_nm=550,A_per_W=[.4,.5])])
args = dict(channels=dict(signal=channel))
with TemporaryDirectory() as tmp:
    path = Path(tmp)/"bank.json"
    path.write_text(json.dumps(report,allow_nan=False))
    out = json.loads(subprocess.check_output(
        [sys.executable,"-IS",order_meter.__file__,str(path),"--instrument"],input=json.dumps(args),text=True))
assert out["accepted"]==["half"]
assert out["designs"]["narrow"]["system"]=="pass"
assert out["designs"]["narrow"]["validation"]=="fail"
for label,row in out["designs"].items():
    for key,scenario in row["scenarios"].items():
        current = scenario["channels"]["signal"]["fine"]["covered_current_A"]
        watts = report["records"][label][key]["checks"][0]["fine"]["collected_W"]
        assert current==[.4*watts,.5*watts+1e-6]
        print(label,key,current)
def status():
    return order_meter.instrument(report,**args)["designs"]["half"]["status"]
channel["required_A"] = [0,1e-6]
assert status()=="fail"
channel["required_A"] = [0,.001]
channel["response"] = []
assert status()=="unresolved"
channel["response"] = [dict(wavelength_nm=550,A_per_W=[.4,.5])]
report.update(holdouts=[],validation={k:[] for k in report["shortlist"]})
assert status()=="unresolved"
