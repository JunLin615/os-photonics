"""Independent sampled Skellam tails and witness replay."""
from math import pi
import cmath
from scipy.stats import skellam
from os_photonics.shared_reference import assess, coincidence
from os_photonics.mode_counts import H, C

p = H*C/(532e-9)
unit = p**.5
a = [(unit*(1+.4j), .1*unit), (unit, .05*unit)]
b = [(unit*(2-.5j), .1*unit)]
assert coincidence(a, b) is None
for rows in ((a, a), (a, [(unit, 0.)]), ([(1j, .6)], [(1+1j, .6)])):
    witness = coincidence(*rows)
    z = complex(*witness["amplitude"])
    for data, i in zip(rows, witness["indices"]):
        c, r = data[i]
        assert abs(z-c) <= r

args = dict(wavelength_nm=532, reference_W=25*p, reference_error=.01,
            efficiency=1., seconds=10, dark_s=2.)
for left, right in ((a, b), (b, a)):
    out = assess(first=left, second=right, **args)
    assert out["status"] == "bounded" and out["low_index"] == int(left is b)
    k = out["max_low_difference"]
    for i, rows in enumerate((a, b)):
        for c, r in rows:
            for phase in range(10):
                v = c+r*cmath.exp(2j*pi*phase/10)
                for j in range(8):
                    ref = 5*unit*(1+.01*cmath.exp(2j*pi*j/8))
                    means = [10*(2+abs(v+s*ref)**2/(2*p)) for s in (1,-1)]
                    tail = (skellam.sf if i == 0 else skellam.cdf)(k, *means)
                    assert tail <= out["tails"][i]+1e-13
