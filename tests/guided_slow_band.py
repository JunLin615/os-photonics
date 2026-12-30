"""Check a variable-speed comparison and separation of advance from time."""
from fractions import Fraction
from flint import ctx
import numpy as np
from os_photonics.guided_ramp_arb import check, slow_band


def run():
    # Distinct stretches from one to five. Check all corners against
    # suffix minima, with a dense numerical control of the actual cosine.
    for steps in (24, 96):
        edges = np.linspace(-np.pi, np.pi/4, steps+1)
        duration = np.linspace(1., 5., steps)*5/(8*steps)
        times = np.r_[0., np.cumsum(duration)]
        sample = np.linspace(0., times[-1], 5001)
        phase = np.interp(sample, times, edges)
        assert np.diff(phase).max() <= 2*np.pi*sample[1]+1e-13
        for i in range(steps):
            c = min(np.cos(edges[i]), np.cos(edges[-1]))
            floor = .6+.36*c-.005*(1+abs(c))
            for sign in (-1., 1.):
                for other in (-1., 1.):
                    power = .6+sign*.005+(.36+other*.005)*np.cos(phase[sample >= times[i]])
                    assert min(power) >= floor-1e-14
    band = slow_band(".04", 5, segments=64, steps=24)
    assert band["status"] == "exit" and band["limit_s"] is None
    cycles = 1+Fraction(5*band["fastest_reference"]["step"], 8*24)
    assert Fraction(band["limit_cycles"]) == cycles
    missing = slow_band(".09", 5, segments=64, steps=24)
    assert missing["status"] == "unresolved" and missing["limit_cycles"] is None
    for drift in (-1, 120, True):
        with np.testing.assert_raises(ValueError):
            check(64, ".04", drift_mW=drift)


if __name__ == "__main__":
    with ctx.workprec(96):
        run()
