"""Nested unmixing and exhaustive pair partitions for small signed sets."""
from itertools import combinations, combinations_with_replacement
import numpy as np
from os_photonics.green_jones import _outer_pairs, nested_basis, nested_weights, basis

for size in range(1, 10):
    for modes in combinations(range(-4, 5), size):
        active = modes
        pairs = []
        while active:
            new = _outer_pairs(active)
            assert len(set(map(sum, new))) == len(new)
            pairs.extend(new)
            active = active[1:-1]
        assert sorted(pairs) == list(combinations_with_replacement(modes, 2))


def profile(j, weight):
    return lambda r, u: .001*weight*(2*r-1)*(r*np.sqrt(1-u*u))**abs(j)


weights = {-2: 1j, -1: .2, 0: -.1j, 1: 0, 2: .6}
settings = dict(radius_nm=142.08, wavelength_nm=532, order=6, radial=10, polar=12,
                core=1.5+.01j, irradiance_W_m2=1000)
saved = nested_basis(harmonics={j: profile(j, 1) for j in reversed(weights)}, **settings)
actual = nested_weights(expansion=saved, weights=weights)
expected = basis(harmonics={j: profile(j, v) for j, v in weights.items()}, degrees=2, **settings)
for k in expected:
    np.testing.assert_allclose(actual[k]["terms_nm"], expected[k]["terms_nm"], rtol=0, atol=1e-10)
for bad in ({}, {-2: 1}, {**weights, 1: np.nan}, {**weights, 3: 1}):
    with np.testing.assert_raises(ValueError):
        nested_weights(expansion=saved, weights=bad)
