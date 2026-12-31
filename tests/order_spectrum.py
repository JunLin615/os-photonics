"""Off-grid Jones matrix, receiver and diffraction cutoff checks."""
import json
import subprocess
import sys
from tempfile import NamedTemporaryFile
from os_photonics import order_bank, order_spectrum, order_meter
from os_photonics.utilities import guide

job=guide("order_bank")["example"]
job["nodes"]=[dict(job["nodes"][0],wavelength_nm=w) for w in (600,605,610)]
bank=order_bank.solve(**job)
settings=dict(knots_nm=[600,610],tolerance=.002,max_step_nm=10)
table=order_spectrum.reduce(bank,**settings)
assert table["status"]=="tested"
assert order_spectrum.read(table,590)["status"]=="outside"
assert order_spectrum.read(table,600)["status"]=="exact"
with NamedTemporaryFile("w") as f:
    json.dump(table,f)
    f.flush()
    result=json.loads(subprocess.check_output([sys.executable,"-I","-S",order_spectrum.__file__,f.name,"607"]))
assert result["status"]=="interpolated"
node=dict(job["nodes"][0],wavelength_nm=607)
fresh=order_bank.solve(**dict(job,nodes=[node]))
actual=fresh["nodes"][0]
assert order_bank._change(result["orders"],actual["orders"])<.002
for o,r in zip(result["orders"],actual["orders"]):
    assert max(abs(a-b) for a,b in zip(o["direction"],r["direction"]))<1e-14
inputs=dict(lines=[dict(wavelength_nm=607,angle_deg=19,azimuth_deg=31,
            jones=[[.6,0],[0,.8]],power_W=.001)],axis=[0,0,1],half_angle_deg=80)
values=[order_spectrum.receive(table,**inputs)["collected_W"],order_meter.read(fresh,**inputs)["collected_W"]]
print(table["intervals"],values)
assert abs(values[0]-values[1])<2e-6
strict=order_spectrum.reduce(bank,**dict(settings,tolerance=0))
assert not order_spectrum.read(strict,607)["orders"]
job.update(solver="rcwa",harmonics=[3,5],geometry=dict(period_nm=604,
           layers=[dict(thickness_nm=80,segments=[[604,"g"]])]),
           nodes=[dict(wavelength_nm=w,angle_deg=0,materials=dict(g=1.4)) for w in (600,605,610)])
cut=order_spectrum.reduce(order_bank.solve(**job),**settings)
assert "order_change" in cut["intervals"][0]["reasons"]
assert order_spectrum.read(cut,609)["orders"]==[]

assert order_spectrum.receive(strict,**inputs)["unresolved_W"]==.001
assert order_spectrum.receive(cut,**inputs)["missing_W"]==.001
