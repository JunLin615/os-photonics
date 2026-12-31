"""Shared field solve and independent supported receiver domains."""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from os_photonics.cubepolar import build, read_bank

receive = dict(source="synthetic", irradiance_W_m2=1000,
               reference_sqrt_W=[1e-8,2e-9], phase_rad=[0,1])
lower = dict(na=1.3, analyzer=[0,1,0], receive=receive)
upper = dict(side="upper", na=.8, analyzer=[1,0,0], receive=receive)
case = dict(task="array_patch", source="synthetic", pixel_nm=30, periods=[1,1],
            indices=[[[1.4,.04]]], irradiance_W_m2=1000,
            support=dict(n=1.5,gap_nm=60,feedback_rtol=1e-11, collections=[lower,upper]))
query = dict(angle_deg=17,azimuth_deg=26,wavelength_nm=532,ensemble=[[1,[.6,0],[0,.8]]])
angular = build(case,wavelengths_nm=[532],incidence_deg=[[17,26]])
rays = [dict(query,weight=1)]
with tempfile.TemporaryDirectory() as folder:
    path = Path(folder)/"bank.json"
    path.write_text(json.dumps(angular,allow_nan=False))
    reader = Path(__file__).resolve().parents[1]/"os_photonics"/"cubepolar.py"
    reply = json.loads(subprocess.check_output([sys.executable,"-I","-S",str(reader),str(path)],
                                               input=json.dumps(dict(rays=rays)),text=True))
assert reply["status"] == "computed"
fixed = dict(case,angle_deg=17,azimuth_deg=26)
for i,d in enumerate([lower,upper]):
    single = build(dict(fixed,support=dict(n=1.5,gap_nm=60,feedback_rtol=1e-11,collection=d)), wavelengths_nm=[532])
    assert single == angular["channels"][i]["spectra"][0]
    assert reply["channels"][i]["covered_weight"] == 1
bank = build(dict(fixed,support=dict(n=1.5,gap_nm=60,feedback_rtol=1e-11,collections=[lower,dict(upper,na=1.1)])),
             wavelengths_nm=[532])
out = read_bank(bank,**query)
assert out["status"] == "partial" and [r["status"] for r in out["channels"]] == ["computed","error"]
assert out["channels"][0]["signal_W"] == reply["channels"][0]["covered_contribution"]["signal_W"]
