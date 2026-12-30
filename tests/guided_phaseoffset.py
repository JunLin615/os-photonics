"""Independent corner and sphere controls on the cosine suffix floor."""
from itertools import product
from flint import arb, ctx
import numpy as np
from os_photonics.guided_ramp_arb import _drifting, check


def run():
    d = arb(".005")
    # A direct phase minimization with adverse quadrature signs.
    exact = arb(".595")-(arb(".365")**2+d**2).sqrt()
    full = _drifting(arb(-1), d, "box")
    assert full.overlaps(exact) and full < arb(".23")
    for c0 in (-1., -.99999, -.99, -.2, 0., .1, .75, 1.):
        angles = np.linspace(-np.arccos(c0), np.arccos(c0), 5001)
        c, s = np.cos(angles), np.sin(angles)
        box = float(_drifting(arb(c0), d, "box"))
        ball = float(_drifting(arb(c0), d, "ball"))
        assert box <= ball
        for x, y, z in product((-.005, .005), repeat=3):
            assert min(.6+x+(.36+y)*c+z*s) >= box-1e-14
        k = -.005/np.sqrt(2.)
        witness = .6+k+(.36+k*c)*c+k*s*s
        assert abs(min(witness)-ball) < 1e-14
    for options in (dict(drift_shape="other"), dict(drift_shape="box", drift_mW=119)):
        with np.testing.assert_raises(ValueError):
            check(64, ".08", **options)


if __name__ == "__main__":
    with ctx.workprec(96):
        run()
