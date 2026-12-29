"""Run from outside the checkout after installing the package."""
import json
import subprocess
import sys

from os_photonics import solve

case = dict(task="film", wavelength_nm=532, angle_deg=45, substrate_n=1.5,
            layers=[dict(n=[2, 0.3], thickness_nm=80)])
batch = [dict(case, polarization=p) for p in ("s", "p")]
results = solve(batch)
cli = subprocess.check_output([sys.executable, "-m", "os_photonics"],
                              input=json.dumps(batch), text=True)
assert json.loads(cli) == results
for item, expected in zip(results, (0.31144624854166164, 0.4093049160821809)):
    assert abs(item["result"]["A"] - expected) < 1e-12
