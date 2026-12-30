"""The fourth finite difference preserves all cubic observations."""
from fractions import Fraction as F
from os_photonics.line_metamer import alternatives, mix, moments, spectrum

a = spectrum([-1, 0, 1], [1, 6, 1])
b = spectrum(["-1/2", "1/2"], [1, 1])
assert moments(a) == moments(b) == (1, 0, F(1, 4), 0)
assert list(alternatives(a, b)) == [a, b]
assert set(tuple(d.items()) for d in alternatives(mix(a, b, "1/2"))) == {
    tuple(d.items()) for d in (mix(a, b, "1/2"), a, b)}
for bad in ([-2], [0, 1], []):
    try:
        spectrum(bad, [1])
    except ValueError:
        continue
    raise AssertionError(bad)
