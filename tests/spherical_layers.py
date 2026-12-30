"""Analytic interface controls and independent JS recurrence comparisons."""
import numpy as np
from os_photonics import solve
from os_photonics.spherical_layers import standing, coefficients

angles = [0, 17, 45, 83, 90, 129, 164, 180]
common = dict(wavelength_nm=532, radii_nm=[71.04, 142.08], order=16)
light = dict(nodes=28, angles_deg=angles, irradiance_W_m2=1000, spin=1)
n = 1.5+.01j
single = standing(**common, **light, indices=[n, n], counter=1j)
pair = standing(**common, **dict(light, spin=-1), indices=[n, n], counter=1j)
assert single["torque_Nm"] == -pair["torque_Nm"]
assert single["axial_N"] == pair["axial_N"]
mie, coated = [r["result"] for r in solve([
    dict(task="mie", radius_nm=142.08, wavelength_nm=532, n=[1.5, .01], max_order=16,
         counter=dict(amplitude=[0, 1]), force_irradiance_W_m2=1000, angles_deg=angles),
    dict(task="coatedsphere", core_radius_nm=71.04, radius_nm=142.08, wavelength_nm=532,
         core_n=[1.32, .03], shell_n=[1.58, .02], max_order=16, angles_deg=angles)])]
js = mie["standing"]
assert abs(single["axial_N"]-js["longitudinal_N"]) <= 1e-28
assert abs(single["net_W"]-js["absorption_nm2"]*1e-15) <= 1e-18
assert abs(single["torque_Nm"]-js["absorption_nm2"]*1e-15*532e-9/(2*np.pi*299792458)) <= 1e-33
other = standing(**common, **light, indices=[1.32+.03j, 1.58+.02j], counter=0j)
for out, ref in ((single, js), (other, coated)):
    expected = [[complex(*row[k]) for k in ("S1", "S2")] for row in ref["angular"]]
    np.testing.assert_allclose(out["amplitude"], expected, rtol=0, atol=1e-12)
vacuum = coefficients(**common, indices=[1, 1])
assert np.max(abs(vacuum)) < 1e-14
for bad in (dict(radii_nm=[80, 60]), dict(order=17), dict(indices=[1, 1-.01j])):
    try:
        coefficients(**dict(common, indices=[n, n]) | bad)
    except ValueError:
        continue
    raise AssertionError(bad)
