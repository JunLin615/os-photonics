"""Unequal gains, clocked darks and photon versus power weighting."""
from itertools import product
from os_photonics.spectral_centroid import infer

case = dict(source="two lines", kind="synthetic", center_nm=532, half_nm=.05,
            counts=[10**8+12, 5*10**7+30], dark_counts=[120, 300],
            dark_duration_ratio=10, red_gain=[2, 2], efficiency_error=0,
            split_error=0, alpha=.005, stable_dark=True, stationary=True,
            linear_poisson=True, unsaturated=True, power_response=True)
out = infer(**case)
a, b = out["normalized"]
assert -.002 < a < 0 < b < .002
broad = dict(case, red_gain=[1.9, 2.1], efficiency_error=.1, split_error=.02)
a, b = infer(**broad)["normalized"]
for g, u, v, offset in product(broad["red_gain"], [.9, 1.1], [.9, 1.1], [-.02, .02]):
    r, blue = 10**8/g/u, 5*10**7/v
    assert a <= 2*(r/(r+blue)+offset)-1 <= b
assert infer(**dict(case, counts=[0, 0], dark_counts=[0, 0]))["normalized"] == [-1., 1.]
assert infer(**dict(case, counts=[0, 0], dark_counts=[10**7]*2))["status"] == "incompatible"
for bad in (dict(power_response=False), dict(stable_dark=False), dict(red_gain=[0, 1]),
            dict(half_nm=533), dict(dark_duration_ratio=0), dict(counts=[0, True])):
    try:
        infer(**dict(case, **bad))
    except ValueError:
        continue
    raise AssertionError(bad)

# Equal powers, wavelength-independent quantum efficiency: the numbers
# of registered photons are proportional to the two wavelengths.
c, h = 532, .05
measured = ((c-h)**2+(c+h)**2)/(2*c)
assert abs((measured-c)-h*h/c) < 1e-12 and measured > c
