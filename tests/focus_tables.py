"""Piecewise thermal dispersion with a knot inside the heated film."""
from pathlib import Path
import runpy
import json
from os_photonics.focus_feedback import run

data = runpy.run_path(str(Path(__file__).with_name("focus_volume.py")))["data"]
a,b = data["case"]
def table(k):
    planes = [dict(temperature_K=t,material=dict(source="synthetic",samples=[
        [500,1.24,k+v],[700,1.34,k+v]]))
        for t,v in [(295,0),(310,.01),(400,.012)]]
    return dict(thermal_index=dict(kind="synthetic",source="synthetic",planes=planes))

def check(n,t,w,k):
    v = (t-295)*.01/15 if t<=310 else .01+(t-310)*.002/90
    assert abs(n[0]-1.24-(w-500)*.0005)<1e-13
    assert abs(n[1]-k-v)<1e-13

a["support_layers"][0].update(n=table(.12),n_z=table(.03))
a["cells"][0]["n"] = table(.15)
data["line_laws"] = [[{},{},{}]]*2
out = run(**data)
json.dumps(out,allow_nan=False)
assert out["status"]=="computed"
for hot in out["case"]:
    check(hot["cells"][0]["n"],300+out["history"][-1]["material_rise_K"][-1],
          hot["wavelength_nm"],.15)

for c in a,b:
    for key in ("cells","pitch_nm","near_nm","receivers"):
        del c[key]
data.update(local_columns=True,line_laws=[[{},{}]]*2)
out = run(**data)
assert out["status"]=="computed"
temps = out["history"][-1]["temperature_K"]
print(min(temps[:9]),max(temps[:9]))
assert min(temps[:9])<310<max(temps[:9])
for line in out["case"]:
    for x,hot in enumerate(line):
        for j,layer in enumerate(hot["support_layers"][:3]):
            for axis,k in [("n",.12),("n_z",.03)]:
                check(layer[axis],temps[6-3*j+x],hot["wavelength_nm"],k)
try:
    run(**dict(data,valid_K=[294,400]))
except ValueError as exc:
    assert "span valid_K" in str(exc)
else:
    raise AssertionError("accepted extrapolation")
