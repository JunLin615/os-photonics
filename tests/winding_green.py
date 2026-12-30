"""Green response obeys perturbation order and excludes unsupported modes."""
import numpy as np
from os_photonics.winding_green import solve


def run(d, **kwargs):
    args = dict(radius_nm=142.08, wavelength_nm=532, spin=1, counter=1j, core=1.5+.01j,
                winding=-1, order=8, polar=16, radial=16, degrees=3, cosines=[-.3, .4],
                delta_index=lambda r, u: d*(2*r-1)*r*np.sqrt(1-u*u))
    return solve(**dict(args, **kwargs))


zero = run(0)
assert zero["modes"] == [0, -1, -2]
assert not np.any(zero["far_nm"]) and not np.any(zero["electric_terms"][1:])
a, b = run(.005), run(.0025j)
for i in range(3):
    assert np.linalg.norm(a["far_nm"][i]) > 0
    for key, k in (("far_nm", i), ("electric_terms", i+1)):
        np.testing.assert_allclose(b[key][k], a[key][k]*(.5j)**(i+1), rtol=1e-10, atol=1e-20)
for d, args in [(.1, {}), (0, dict(winding=3)), (0, dict(cosines=[1]))]:
    try:
        run(d, **args)
    except ValueError:
        continue
    raise AssertionError("invalid input")
