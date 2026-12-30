"""Exact photon-counting controls for coherent mode comparisons."""
from math import exp, isclose
from scipy.stats import poisson
from os_photonics.mode_counts import bounds, compare

for a, b, k in ((0., 1., 0), (1., 4., 2), (10., 12., 10), (100., 110., 104)):
    exact = (poisson.sf(k, a)+poisson.cdf(k, b))/2
    result = bounds(distance_rate_s=(a**.5-b**.5)**2, seconds=1, target_error=.05)
    assert result["lower"] <= exact <= result["upper"]

case = dict(field=[1e-9j], difference=[-2e-9j], wavelength_nm=532,
            efficiency=1, reference_W=1e-16, dark_s=0, seconds=1, target_error=.05)
row = compare(**case)
assert row["direct"]["status"] == "excluded" and row["direct"]["necessary_s"] is None
assert row["balanced"]["status"] == "sufficient"
assert isclose(row["balanced"]["necessary_s"], row["minimum_s"], rel_tol=1e-14)
assert isclose(compare(**dict(case, reference_W=1.))["balanced"]["necessary_s"],
               row["minimum_s"], rel_tol=1e-14)
assert compare(**dict(case, dark_s=1000.))["balanced"]["necessary_s"] > row["minimum_s"]
same = compare(**dict(case, difference=[0j]))
assert same["risk_floor"] == .5 and same["minimum_s"] is None
assert bounds(distance_rate_s=0., seconds=1, target_error=.49999999999999994)["status"] == "excluded"
