import numpy as np
from os_photonics.reference_change import bound

case = dict(covariance=np.eye(4), coefficients=np.zeros((4, 2)), shift=1.,
            drift_coefficients=np.vstack((np.zeros((2, 2)), np.eye(2))),
            panels=128, radius=.25, tolerance=1e-8)
for r in (0., .1, .3, .5):
    out = bound(**case, reference_error=r)
    expected = max(0., 1-2*r*np.sqrt(2))
    assert out["lower"] <= expected <= out["upper"]+1e-14
    assert out["status"] == ("overlap" if expected < .5 else "separated")

for n in (3, 7, 64, 128):
    for r in (0., .01, .12, .499):
        out = bound(**dict(case, panels=n), reference_error=r, support=True)
        expected = max(0., 1-2*r*np.sqrt(2))
        assert out["chord_lower"] <= out["lower"] <= expected+1e-14
        assert expected <= out["upper"]+1e-14
