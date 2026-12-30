"""Independent radial integral, input permutation and unresolved moment fit."""
import numpy as np
from scipy.integrate import quad
from os_photonics.radial_sampling import directions

r = np.cbrt((np.arange(24)+.5)/24)
points = np.column_stack([r, 0*r, 0*r])
for a in (0., .5, .83):
    def ramp(t):
        return max(0, t-a)/(1-a)

    mean = quad(lambda t: 3*t*t*ramp(t), 0, 1, points=[a])[0]
    if a == .5:
        np.testing.assert_allclose(mean, 17/32, rtol=1e-14)
    args = dict(radius_nm=2, volumes_nm3=np.ones(24), kink=a)
    d = directions(sites_nm=2*points, **args)
    back = directions(sites_nm=2*points[::-1], **args)
    assert d["matched"] is not None
    for name in ("point", "shell", "matched"):
        y = d[name]
        np.testing.assert_allclose(y, back[name][::-1], atol=1e-12)
        assert np.all(np.diff(y) >= -1e-12) and min(y) >= -mean-1e-12 and max(y) <= 1-mean+1e-12
    for p in (0, 2, 4):
        value = quad(lambda t: 3*t**(2+p)*(ramp(t)-mean), 0, 1, points=[a])[0]
        assert abs(r**p@d["matched"]/24-value) <= 1e-10
    assert abs(d["shell"].mean()) <= 1e-12

single = dict(sites_nm=[[.2, 0, 0], [-.2, 0, 0]], volumes_nm3=[1, 2], radius_nm=1)
d = directions(**single)
assert d["matched"] is None and np.max(abs(d["shell"])) <= 1e-14
for change in (dict(radius_nm=0), dict(radius_nm=.1), dict(kink=1), dict(volumes_nm3=[0, 1])):
    try:
        directions(**dict(single, **change))
    except ValueError:
        continue
    raise AssertionError(change)
