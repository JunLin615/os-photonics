"""Isolated no-site-packages reader against native coherent heat integration."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import numpy as np
from os_photonics import hybrid_mechanics, hybrid_heat
from os_photonics.utilities import guide

case = guide("hybrid_mechanics")["example"]
layer = case["band"]["parameters"]["layers"][0]
layer.update(k_clad=.002,padding=[1,1])
layer["guide"]["angle_rad"]=.12
r = hybrid_mechanics.solve(**case)
t = r["tables"][0]
reader = Path(__file__).resolve().parents[1]/"os_photonics"/"port_receiver.py"
args = dict(source="synthetic",channels=t["channels"],reference_planes_nm=t["reference_planes_nm"],
            phase=r["phase"],power_unit="W",lines=[dict(frequency_Hz=f,
            incident=[[.001,0],[0,.002],[0,.001],[-.001,0]]) for f in case["band"]["frequencies_Hz"]])
with TemporaryDirectory() as folder:
    path = Path(folder)/"guide.json"
    path.write_text(json.dumps(r))
    def read():
        return json.loads(subprocess.check_output([sys.executable,"-I","-S",str(reader),
                          str(path),"--heat-fraction",".8"],input=json.dumps(args),text=True))
    out = read()
    native = hybrid_heat.band(**args,report=r,index=0,heat_fraction=.8)["covered"]
    assert out["grids"][0]["frame"]=="rotated_section"
    assert np.allclose(native["heat_W"],out["covered_sections"][0]["heat_W"],atol=1e-21,rtol=1e-12)
    assert abs(native["outside_W"]-out["covered_sections"][0]["outside_W"])<1e-20
    assert max(abs(s["balance_W"]) for s in out["receiver"]["lines"])<1e-17
    print(sum(native["heat_W"]),native["outside_W"])
    args["lines"].append(dict(args["lines"][0],frequency_Hz="190e12"))
    partial = read()
    assert partial["status"]=="partial" and partial["grids"] is None
    assert partial["covered_sections"]==out["covered_sections"]
