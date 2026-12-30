"""Paired winding Gram checks with unequal point counts and signed weights."""
import numpy as np
from os_photonics.sideband_forms import forms, roll_floor
from os_photonics.cylindrical_recoil import winding_increment

rng = np.random.default_rng(917)
sources = []
for n in (2, 4, 7):
    p = rng.normal(size=(2, n, 3))+1j*rng.normal(size=(2, n, 3))
    sources.append((rng.normal(size=(n, 3))*80, *p))
args = dict(direction=[.6, 0, .8], wavelength_nm=583, irradiance_W_m2=123,
            winding=-3, nodes=11, cutoff=10)
a = forms(sources=sources, **args)
assert a.shape == (4, 4, 3, 3)
np.testing.assert_array_equal(a, a.swapaxes(-1, -2))
np.testing.assert_array_equal(a[:, 2], -a[:, 3])
assert np.all(np.linalg.eigvalsh(a[:, 3]) > 0)
for w in (np.array([.5, .3, .2]), np.array([-1, 2, .7])):
    for phase, row in zip((1, 1j, -1, -1j), w@a@w):
        moments = []
        for scale, (r, forward, reverse) in zip(w, sources):
            for site, q in zip(r, scale*(forward+phase*reverse)):
                moments.append(dict(center_nm=site, moment_nm3=np.column_stack([q.real, q.imag])))
        result = winding_increment(**args, paired=True, difference_moments=moments)
        expected = [result[k] for k in ("axial_N", "torque_Nm", "net_W", "other_W")]
        np.testing.assert_allclose(row, expected, rtol=1e-11, atol=0)
for invalid in ([], [(r, forward[:-1], reverse)], [(r*1j, forward, reverse)]):
    with np.testing.assert_raises(ValueError):
        forms(sources=invalid, **args)

# Two coherent attenuations per axis, exact minimum on axis 1.
t = np.array([1., 3., 2., 4.])
power = np.array([3., 2., 1., 2.])[:, None, None]*np.outer(t, t)
for spread in (0, .25, 1, None):
    floor = roll_floor(power, np.pi-.1, .3, spread=spread, pieces=7, iterations=4)
    exact = (2-(1 if spread is None else spread))**2
    np.testing.assert_allclose([floor["lower_W"], floor["upper_W"]], exact, atol=1e-12)
for invalid in (-1, 1.01, np.nan):
    with np.testing.assert_raises(ValueError):
        roll_floor(power, 0., 1., spread=invalid, pieces=1, iterations=1)
