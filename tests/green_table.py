"""Offline reader comparison against independent surface tractions."""
import json
from pathlib import Path
import subprocess
import sys
import numpy as np
from os_photonics import shell_table
from os_photonics.green_stress import series, radiation, export
from os_photonics.vector_shell import surface_stress

model = series(radius_nm=142.08, wavelength_nm=532, core=1.5+.01j, counter=1j,
               spin=-1, harmonics={1: lambda r, u: .002*(2*r-1)*r*np.sqrt(1-u*u)},
               order=8, polar=16, radial=16, degrees=3, irradiance_W_m2=1000)
table = export(expansion=model, source="synthetic", nominal=.002, contrasts=[0, .002])
for degree, contrast in ((0, 0), (3, .002)):
    req = dict(table=table, contrast=contrast, angle_deg=0)
    result = json.loads(subprocess.check_output([sys.executable, "-I", "-S",
                        str(Path(shell_table.__file__))], input=json.dumps(req), text=True))
    out = radiation(expansion=model, degree=degree)
    load = surface_stress(radiation=out["radiation"], surface_nm=300, polar=22,
                          azimuth=45, energy=True)
    for key, atol in (("force_N", 1e-31), ("torque_vector_Nm", 1e-38), ("net_W", 1e-22)):
        np.testing.assert_allclose(result[key], load[key], atol=atol, rtol=1e-10)
    np.testing.assert_allclose(result["power_W"], out["power_W"], rtol=1e-11, atol=1e-36)
assert shell_table.read(table=table, contrast=.001, angle_deg=0)["status"] == "uncovered"
