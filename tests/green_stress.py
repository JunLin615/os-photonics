"""Uniform loss, spin reversal and lossless exterior checks."""
import numpy as np
from os_photonics.green_stress import series, radiation
from os_photonics.vector_shell import surface_stress

omega = 2*np.pi*299792458/532e-9


def trial(spin, loss):
    model = series(radius_nm=142.08, wavelength_nm=532, core=1.5+1j*loss, counter=1j,
                   spin=spin, harmonics={0: lambda r, u: 0*r+0*u}, order=8, polar=16,
                   radial=16, degrees=2, irradiance_W_m2=1000)
    out = radiation(expansion=model, degree=2)
    assert out["power_W"][out["m"] != spin].sum() == 0
    load = surface_stress(radiation=out["radiation"], surface_nm=300, polar=22,
                          azimuth=45, energy=True)
    np.testing.assert_allclose(load["torque_vector_Nm"]*omega, [0, 0, spin*load["net_W"]],
                               atol=1e-22, rtol=1e-10)
    return load


positive, negative = [trial(s, .01) for s in (1, -1)]
assert positive["net_W"] > 0
np.testing.assert_allclose(positive["force_N"], negative["force_N"], atol=1e-31)
assert abs(trial(1, 0)["net_W"]) < 1e-22
