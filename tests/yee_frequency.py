"""Synthetic open lattice vs a gated cavity using one geometry and receiver."""
from os_photonics import workflow, yee_frequency, yee_geometry
import numpy as np
import json
import subprocess
import sys

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
job = json.loads(subprocess.check_output(cmd+["--frequency-example"]))
assert job == workflow.pulse_example(frequency=True)
steps = job["steps"]
args = steps[-1]["arguments"]
out = json.loads(subprocess.check_output(cmd, input=json.dumps(job).encode()))["results"]
assert out["lines"][0]["status"] == "outside_common_band"
for row, ref in zip(out["lines"][1:], out["pulse"]["lines"]):
    x = complex(*row["fine"]["channels"]["x"]["amplitude"])
    assert abs(x-1) > 1e-6
    np.testing.assert_allclose(x+complex(*row["pulse_minus_open"]["x"]),
                               complex(*ref["channels"]["x"]["amplitude"]))
    print(row["status"],row["receiver_change"], x, row["pulse_minus_open"])
geom = steps[0]["arguments"]
geom["materials"]["glass"].update(epsilon_r=1.,sigma_S_m=0.)
args.pop("pulse")
args.update(geometry=yee_geometry.build(**geom), wavelengths_nm=[550], fields=True)
r = next(yee_frequency.lines(**args))
assert r["total"] == r["incident"]
np.testing.assert_allclose(r["fine"]["channels"]["x"]["amplitude"], [1,0])
p = r["total"]["planes"][0]
q = 2*np.arcsin(np.pi*50/550)
np.testing.assert_allclose(complex(*p["E_V_m"][0][0][0][0]),np.exp(5j*q)*np.cos(q/2))
