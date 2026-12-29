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

additional = [
    dict(task="waves", wavelength_nm=500, dx_nm=200, dy_nm=200, z_nm=125,
         field=[[[1, 0]]]),
    dict(task="modes", wavelength_nm=1000, n_core=2, n_clad=1.45,
         thickness_nm=500, polarization="TE", x_nm=[-250, 0, 250]),
    dict(task="grating", wavelength_nm=532, period_nm=800, thickness_nm=180,
         fill=0.5, ridge_n=1.8, groove_n=1, substrate_n=1.5),
    dict(task="beam", source="synthetic", stack={"substrate_n": 1.5},
         rays=[dict(wavelength_nm=532, angle_deg=0, polarization="p",
                    band="pump", point_m=[0, 0, 0], power_W=1)]),
]
waves, slab, grating, beam = [item["result"] for item in solve(additional)]
assert abs(waves["field"][0][0][1] - 1) < 1e-12
assert 1.45 < slab["modes"][0]["n_eff"] < 2
assert abs(grating["balance_error"]) < 1e-10
assert abs(beam["bands"]["pump"]["transmitted_W"] - 0.96) < 1e-12
