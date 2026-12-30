"""Analytic complex nulls, gain disks and exact low-count tail sums."""
from math import exp
import numpy as np
from os_photonics.dark_port import design, powers, threshold
from os_photonics.mode_counts import H, C

basis = [[1, 1j, 0], [0, 0, 3]]
target = [2, 0, 1]
u = design(target=target, reject=basis)
np.testing.assert_allclose(u, np.array([1, -1j, 0])/np.sqrt(2), atol=1e-15)
np.testing.assert_allclose(np.asarray(basis)@u.conj(), 0, atol=1e-15)
np.testing.assert_allclose(powers(field=target, mode=None, gain_error=.1, field_error=.2),
                           [5*.7**2, 5*1.3**2])
with np.testing.assert_raises(ArithmeticError):
    design(target=basis[0], reject=basis)
with np.testing.assert_raises(ArithmeticError):
    design(target=target, reject=[basis[1]]*2)

p = H*C/(532e-9)
params = dict(wavelength_nm=532, seconds=1, dark_s=0, efficiency=1)
for x, y in ((0, 4), (1, 4), (3, 5), (10, 11)):
    result = threshold(first_W=[y*p, (y+1)*p], second_W=[0, x*p], **params)
    def cdf(k, z):
        value = term = exp(-z)
        for i in range(1, k+1):
            term *= z/i
            value += term
        return value
    scores = [.5*(1-cdf(k, x)+cdf(k, y)) for k in range(32)]
    assert result["low_index"] == 1 and abs(min(scores)-result["risk"]) < 1e-14
assert threshold(first_W=[0, p], second_W=[p, 2*p], **params)["risk"] == .5

from os_photonics.dark_port import balanced, difference_test
from scipy.stats import poisson
ports = balanced(field=[2], mode=[1], reference_W=1, gain_error=0, field_error=0, reference_error=0)
np.testing.assert_allclose(ports, [[4.5, 4.5], [.5, .5]])
test = difference_test(first_W=[[p, p], [3*p, 3*p]], second_W=[[4*p, 4*p], [p, p]],
                       **dict(params, dark_s=1))
k = test["max_low_difference"]
a, b = test["worst_means"]
i = np.arange(70)
exact = .5*(poisson.pmf(i, a[1])@poisson.sf(k+i, a[0])+poisson.pmf(i, b[1])@poisson.cdf(k+i, b[0]))
assert abs(exact-test["upper"]) < 1e-13
