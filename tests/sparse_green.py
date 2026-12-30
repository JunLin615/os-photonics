"""Symmetry, quadratic mixing, and single-harmonic recovery."""
import numpy as np
from os_photonics.winding_green import spectrum, solve

args = dict(radius_nm=142.08, wavelength_nm=532, spin=1, counter=1j, core=1.5+.01j,
            order=8, polar=16, radial=16, degrees=3, cosines=[-.3, .4])


def step(c):
    return lambda r, u: c*(2*r-1)*r*np.sqrt(1-u*u)


a, b = step(.003), step(.002j)
single = spectrum(**args, harmonics={-1: a})
expected = solve(**args, winding=-1, delta_index=a)
for k, m in enumerate(expected["modes"]):
    np.testing.assert_allclose(single["far_terms_nm"][k][m], expected["far_nm"][k], rtol=1e-10)
zero = spectrum(**args, harmonics={0: step(0)})
assert all(not v[1].any() for v in zero["far_terms_nm"])
pair = spectrum(**args, harmonics={-1: a, 1: b})
angle = .71
phase = np.exp(1j*angle)
other = spectrum(**args, harmonics={-1: step(.003*phase), 1: step(.002j/phase)})
assert np.linalg.norm(pair["far_terms_nm"][1][1]) > 1e-10
for base, rotated in zip(pair["far_terms_nm"], other["far_terms_nm"]):
    for m, value in base.items():
        np.testing.assert_allclose(rotated[m], value*phase**(1-m), rtol=1e-10)
try:
    spectrum(**args, harmonics={3: a})
except ValueError:
    pass
else:
    raise AssertionError("out-of-range harmonic")

from os_photonics.winding_green import paths

kept = paths(spin=1, windings=[1, -2], degrees=4, targets=[-4])
assert kept == [[1], [-1, 2], [-3, 0], [-5, -2], [-4]]
single_order = spectrum(**args, harmonics={1: a}, targets=[2])
assert single_order["active"] == [[1], [2], [], []]
assert list(single_order["far_terms_nm"][0]) == [2]
assert not any(single_order["far_terms_nm"][1:])
# m=1 reappears through ±8, but the +8 path needs m=9 at first order.
try:
    spectrum(**args, harmonics={8: a, -8: b}, targets=[1])
except ValueError:
    pass
else:
    raise AssertionError("missing intermediate angular mode")
