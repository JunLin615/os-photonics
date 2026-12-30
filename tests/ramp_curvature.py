from fractions import Fraction as F
from os_photonics.ramp_curvature import coefficients, bump, derivative, peak

q = bump()
for j in (1, 2):
    assert sum(c/(i+j) for i, c in enumerate(q)) == 0
for _ in range(3):
    assert q[0] == sum(q) == 0 and peak(q) > 0
    q = derivative(q)
for j in range(1, 19):
    z = F(j, 19)
    a, b, r = coefficients(edges=[0, 1], knots=[0, z, 1], density=[0, 0, 1-z])[0]
    for n in (0, 1, 2):
        integral = (1-z**(n+2))/(n+2)-z*(1-z**(n+1))/(n+1)
        assert integral == 2*(a/(n+1)+b)/(n+2)+(2*r if n == 2 else 0)
assert coefficients(edges=[0, 1, 3], knots=[0, 1, 3], density=[2, 4, 1]) == [(1, 2, 0), (4, 1, 0)]
