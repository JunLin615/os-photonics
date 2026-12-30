"""Analytic harmonics on two displaced rings, aliasing and negative lobes."""
from os_photonics.ring_heat import reduce_rings
import numpy as np


def rings(n):
    phi = 2*np.pi*np.arange(n)/n
    p = np.stack([np.cos(phi), np.sin(phi), np.ones(n)], axis=1)
    return np.vstack((p, 2*p+1)), np.r_[1+.6*np.cos(2*phi), 2+np.sin(phi)]/n


p, w = rings(13)
args = dict(points_m=p, power_W=w, azimuth=13, count=6)
r = reduce_rings(**args)
x, y = rings(6)
np.testing.assert_allclose(r["points_m"], x, atol=2e-15)
np.testing.assert_allclose(r["power_W"], y, atol=1e-15)
near = reduce_rings(**args, method="nearest")
assert abs(near["total_W"]-3) < 1e-14 and abs(near["raw_W"]-3) > .001
spike = np.eye(26)[1]
assert reduce_rings(**dict(args, power_W=spike))["status"] == "unresolved"
for bad in [dict(count=2), dict(azimuth=12), dict(points_m=p[:-1]),
            dict(power_W=-w), dict(power_W=w*0), dict(method="linear")]:
    with np.testing.assert_raises(ValueError):
        reduce_rings(**dict(args, **bad))
# For a spike at the shared origin the other five samples are positive
# because sin(13*pi*k/6) = sin(pi*k/6) at integer k.
assert reduce_rings(**dict(args, power_W=np.eye(26)[0]))["status"] == "computed"
