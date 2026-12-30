"""Laboratory Jones equivalence and interference torque."""
import numpy as np
from os_photonics.spherical_layers import coefficients
from os_photonics.vacuum_stress import integrate

a, b = coefficients(wavelength_nm=532, radii_nm=[142], indices=[1.5+.01j], order=12)
terms = [dict(l=i+1, a=[u.real, u.imag], b=[v.real, v.imag]) for i, (u, v) in enumerate(zip(a, b))]
q = dict(source="synthetic sphere", terms=terms, wavelength_nm=532, object_nm=142, surface_nm=310,
         nodes=24, irradiance_W_m2=1000, counter=[0, 1])
state = [[.6, 0], [0, .8]]
for key in ("torque_Nm", "force_N", "absorption_nm2"):
    first = integrate(**q, jones=state)[key]
    second = integrate(**q, jones=state, counter_jones=state)[key]
    assert np.linalg.norm(np.subtract(first, second)) <= 1e-12*np.linalg.norm(first)
left, right = [integrate(**q, counter_jones=[[0, 0], [s, 0]]) for s in (1, -1)]
assert abs(left["absorption_nm2"]-right["absorption_nm2"]) < .001
assert left["torque_Nm"][2] < -1e-28 and right["torque_Nm"][2] > 1e-28
assert abs(left["torque_Nm"][2]+right["torque_Nm"][2]) < 1e-33
for bad in ([[0, 0], [0, 0]], [[1, 0]], [[0, 0], [1, np.nan]]):
    with np.testing.assert_raises(ValueError):
        integrate(**q, counter_jones=bad)
