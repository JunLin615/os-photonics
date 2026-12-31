"""Verify a standalone receiver against film and crossed-cell outputs."""
import json
import subprocess
import sys
import tempfile

from os_photonics import solve, order_bank, order_meter
from os_photonics.utilities import guide

args = guide("order_bank")["example"]
bank = order_bank.solve(**args)
node = dict(wavelength_nm=600,angle_deg=19,azimuth_deg=31)
line = dict(**node,power_W=.001,jones=[[2**-.5,0],[0,2**-.5]])
inputs = dict(lines=[line,dict(line,wavelength_nm=599)],axis=[0,0,1],half_angle_deg=90)
r = order_meter.read(bank,**inputs)
assert r["missing_W"]==r["covered_W"]==.001
assert abs(r["deficit_W"])<1e-13 and r["T_W"]==r["collected_W"]
assert any(abs(complex(*o["jones"][0][1]))>.001 for o in bank["nodes"][0]["orders"])
with tempfile.NamedTemporaryFile("w") as f:
    json.dump(bank,f)
    f.flush()
    assert r==json.loads(subprocess.check_output(
        [sys.executable,"-I","-S",order_meter.__file__,f.name],input=json.dumps(inputs),text=True))
unresolved = order_bank.solve(**dict(args,tolerance=1e-10))
assert order_meter.read(unresolved,**inputs)["unresolved_W"]==.001

args.update(solver="rcwa", harmonics=[3,6], geometry=dict(period_nm=820,
            layers=[dict(thickness_nm=130,segments=[[820,"b"]])]),
            nodes=[dict(wavelength_nm=w,angle_deg=19,materials={"b":[n,.02]},substrate_n=1.5)
                   for w,n in [(600,1.45),(620,1.42)]])
bank = order_bank.solve(**args)
lines = [dict(line,wavelength_nm=n["wavelength_nm"],azimuth_deg=0) for n in args["nodes"]]
out = order_meter.read(bank,**dict(inputs,lines=lines))
films = solve([dict(task="film",wavelength_nm=n["wavelength_nm"],angle_deg=19,
               substrate_n=1.5,layers=[dict(n=n["materials"]["b"],thickness_nm=130)],
               polarization=p) for p in "ps" for n in args["nodes"]])
assert abs(out["collected_W"]-.0005*sum(f["result"]["T"] for f in films))<1e-14
print(r["T_W"],out["collected_W"],out["deficit_W"])
