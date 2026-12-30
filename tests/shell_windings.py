"""Check independent index weights and signs against direct rotated solves."""
import numpy as np
from os_photonics.shell_windings import separate, response
from os_photonics.vector_shell import solve

core = 1.5+.01j
settings = dict(wavelength_nm=532, radius_nm=142.08, core=core, spin=-1, counter=1j,
                irradiance_W_m2=1000, order=7, polar=16, azimuth=31, radial=10)


def model(a, b, angle, expansion=None):
    def profile(p):
        xy = (p[..., 0]+1j*p[..., 1])*np.exp(-1j*np.deg2rad(angle))
        return core+.002*(a*xy+b*xy.conj()**2)
    return solve(**settings, shell_index=profile, expansion=expansion)


series = model(1, 1, 0, 5)["series"]
original = series["boundaries"].copy()
for a, b in ((0, 1), (.4-.1j, -1j), (1, 0)):
    out = response(series=series, windings=(1, -2), weights=(a, b), angle_deg=27.)
    ref = model(a, b, 27.)
    np.testing.assert_allclose(out["far_nm"], ref["far_nm"], atol=1e-10, rtol=0)
np.testing.assert_array_equal(original, series["boundaries"])
for updates in (dict(windings=(1, 1)), dict(degree=6), dict(series=dict(series, azimuth=21))):
    with np.testing.assert_raises(ValueError):
        separate(**(dict(series=series, windings=(1, -2), weights=(1, 1)) | updates))
