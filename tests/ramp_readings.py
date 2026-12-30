"""Unknown-dose split calibration and monitor perturbation checks."""
from fractions import Fraction as F

from os_photonics.ramp_readings import readings

opts = dict(counts=[[0, 10**6], [10**8, 0], [10**5, 10**5], [0, 0]],
            dark_means=[[0, 0]]*4, relative_error=0, split_error=0, risk=".01")
narrow = readings(**opts)
wide = readings(**dict(opts, relative_error=".01", split_error=".01"))
assert narrow[0] == (1, 1) and narrow[1][0] == -1 and narrow[2][1] == 1
assert narrow[3][0] < 0 < narrow[3][1] and narrow[4] == (0, 1)
assert all(a <= x <= y <= b for (a, b), (x, y) in zip(wide, narrow))
assert readings(**dict(opts, dark_means=[[100, 100]]*4)) is None
for case in [dict(counts=[]), dict(relative_error=1), dict(risk=0), dict(dark_means=[[0, -1]]*4)]:
    try:
        readings(**dict(opts, **case))
    except ValueError:
        continue
    raise AssertionError(case)


def perturbation():
    from flint import arb, arb_poly
    from os_photonics.ramp_readings import enclose

    x = arb_poly([0, 1])
    # E[x³−x+2*rho] = w−m+4p−2. Use a box containing two point laws.
    boxes = [(1, 1), (0, ".5"), (0, ".25"), (0, ".125"), (".5", 1)]
    v = enclose(boxes=boxes, transition=".1", ramp=".1", panels=12,
                response=(x**3-x, arb_poly([2])), coefficients=[-2, -1, 0, 1, 4], remainder=0)
    for endpoint in (F(-1, 2), F(17, 8)):
        assert v.contains(arb(str(endpoint)))
    assert v.rad() < arb("1.313")


perturbation()
