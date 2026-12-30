"""Bare interpreter replay against negative-helicity, mixed-order boundary data."""
import json
from pathlib import Path
import subprocess
import sys
import numpy as np
from os_photonics.vector_shell import solve, replay
from os_photonics import shell_table

args = dict(radius_nm=133, wavelength_nm=488, core=1.46+.02j, counter=.25-.7j,
            spin=-1, irradiance_W_m2=600, order=8, radial=10, polar=17, azimuth=35)
out = solve(**args, shell_index=lambda p: args["core"]+.002*p[..., 0]+.001j*p[..., 1]**2,
            expansion=3)
series = out["series"]
data = shell_table.export(series=series, source="synthetic negative spin",
                          nominal=.002, contrasts=[-.001, 0., .002])
assert shell_table.read(table=data, contrast=.001, angle_deg=0)["status"] == "uncovered"
for d in data["contrasts"]:
    case = dict(table=data, contrast=d, angle_deg=55)
    raw = subprocess.check_output([sys.executable, "-I", "-S", str(Path(shell_table.__file__))],
                                  input=json.dumps(case).encode())
    result = json.loads(raw)
    ref = replay(series=series, scale=d/.002, angle_deg=55)
    for key, cap in (("force_N", 1e-30), ("torque_vector_Nm", 1e-37),
                     ("power_W", 1e-23), ("net_W", 1e-23)):
        np.testing.assert_allclose(result[key], ref[key], atol=cap, rtol=0)
    uv = np.asarray(result["channels_nm"])@np.array([1, 1j])
    for i, k in enumerate(("U_nm", "V_nm")):
        np.testing.assert_allclose(uv[:, i], ref["radiation"][k], rtol=1e-12, atol=1e-13)
with np.testing.assert_raises(ValueError):
    shell_table.read(table=dict(data, order=7), contrast=.002, angle_deg=0)
