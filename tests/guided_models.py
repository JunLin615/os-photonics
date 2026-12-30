"""A single nuisance direction cannot shift both rows the same way."""
import numpy as np

from os_photonics.guided_depth import depth_models


def check():
    pair = np.array([[1., 0.], [1., 0.]])
    tilt = np.array([[.2], [-.2]])
    data = dict(source="opposite", observed=[.5, .5], heat=[pair-tilt, pair+tilt],
                force=np.zeros((2, 2, 1)), force_ranges=[[0., 1.]], upper=[1., 1.], error=[.01, .01])
    r = depth_models(**data)
    for key in ("finite_hull", "intersection"):
        assert r[key]["status"] == "incompatible"
    np.testing.assert_allclose(r["independent"]["outer_half"]["interval"], [.29, .71])
    np.testing.assert_allclose(r["shared"]["outer_half"]["interval"], [.49, .51])
    wide = depth_models(**dict(data, error=[.21]*2))
    for key in ("finite_hull", "intersection"):
        np.testing.assert_allclose(wide[key]["outer_half"]["interval"], [.49, .51])
    # Random feasible profiles, unequal bin caps and signed force coefficients.
    rng = np.random.default_rng(37)
    h, f = [rng.normal(size=(2, 3, n))+1j*rng.normal(size=(2, 3, n)) for n in [4, 2]]
    for t in np.linspace(0., 1., 5):
        p, g = np.array([.2, .25, .15, .4]), [-.6, .7]
        y = ((1-t)*h[0]+t*h[1]) @ p+((1-t)*f[0]+t*f[1]) @ g
        result = depth_models(source="random", observed=y, heat=h, force=f, force_ranges=[[-.8,-.4],[.3,1.]],
                              upper=[.21,.35,.23,.44], error=[1e-6]*3)
        for key in ("independent", "shared"):
            a, b = result[key]["outer_half"]["interval"]
            assert a <= .45 <= b


if __name__ == "__main__":
    check()
