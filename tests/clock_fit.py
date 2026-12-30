"""A constant calibrator and a time-sensitive receiver pin both factors."""
import numpy as np
from os_photonics.clock_fit import fit, predict

m = dict(coeff=np.zeros((1, 2, 6)), error_K=np.zeros((1, 2)), radius=.25, divided=np.array([False]))
m["coeff"][0, :, 0] = 1.
m["coeff"][0, 1, 1] = 2.
case = dict(model=m, bands_K=[[[2., 2.], [2.5, 2.5]]], multiplier=(0., 3.),
            resolution=1e-6, max_nodes=100)
for n in (1, 100):
    r = fit(**dict(case, max_nodes=n))
    assert r["status"] == ("budget" if n == 1 else "outer")
    assert any(a <= .125 <= b and x <= 2 <= y for a, b, x, y in r["boxes"])
    bounds = predict(model=m, boxes=r["boxes"])
    assert bounds[0, 1, 0] <= 2.5 <= bounds[0, 1, 1]
assert fit(**dict(case, multiplier=(0., 1.)))["status"] == "incompatible"

# A finite gate's numerator is divided by 1+offset. Test an asymmetric
# box independent of any branching decisions and a zero-sensitivity row.
finite = dict(m, divided=np.array([True]))
one = predict(model=finite, boxes=[(.125, .125, 2., 2.)])
np.testing.assert_allclose(one[0, :, 0], [2/1.125, 2.5/1.125])
zero = dict(m, coeff=np.zeros_like(m["coeff"]))
assert fit(**dict(case, model=zero))["status"] == "incompatible"
with np.testing.assert_raises(ValueError):
    predict(model=m, boxes=[])

from os_photonics.clock_fit import inner

fixed = [(0., 0., 0., 5.)]
wide = dict(m, error_K=np.full((1, 2), .1))
bands = [[[1., 2.], [1., 2.]]]
t, x, y = inner(model=wide, boxes=fixed, bands_K=bands)[0]
assert t == 0. and x*.9 >= 1. and y*1.1 <= 2.
np.testing.assert_allclose([x, y], [1/.9, 2/1.1])
assert not inner(model=wide, boxes=fixed, bands_K=case["bands_K"])

from os_photonics.clock_fit import choose_pair, restrict
assert choose_pair(baseline=m, proposed=finite)["selected"] == (0, 1)
assert choose_pair(baseline=zero, proposed=zero)["selected"] is None
outer = [(0., .1, 1., 3.), (.1, .2, 1., 3.)]
tight = restrict(model=m, boxes=outer, bands_K=case["bands_K"])
assert tight == [[.1, .2, 2., 2.]]
assert restrict(model=finite, boxes=outer, bands_K=[[[0, 5], [0, 5]]]) == [list(v) for v in outer]
