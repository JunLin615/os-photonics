"""Signal and pilot readout under unequal shutter backgrounds."""
from os_photonics.quadrature_dark import infer
from os_photonics.line_force import integrated_pilot

n = 10**9
dark = [n//100, n//10, n//20, n//5]


def shot(z):
    return [[round(n*v)+d for v, d in zip((1+z.real, 1-z.real, 1-z.imag, 1+z.imag), dark)]]


calibration = dict(dark_counts=[dark], dark_duration_ratio=1, stable_dark=True, efficiency_error=0.)
args = dict(counts=shot(.4+.2j), photons=n, alpha=.001, **calibration)
fit = infer(**args)
assert abs(fit["centers"][0]-(.4+.2j)) <= fit["errors"][0] < .001
wide = infer(**dict(args, efficiency_error=.1))
assert wide["errors"][0] > .05
assert infer(**dict(args, dark_counts=[[2*n]*4]))["status"] == "incompatible"
huge = infer(**dict(args, photons=1, counts=[dark], dark_counts=[dark]))
assert huge["errors"][0] > 1
for bad in (dict(dark_duration_ratio=0), dict(stable_dark=False), dict(efficiency_error=1),
            dict(dark_counts=[[-1]*4]), dict(dark_counts=[])):
    try:
        infer(**dict(args, **bad))
    except ValueError:
        continue
    raise AssertionError(bad)
timing = dict(common_quadrature_weights=True, max_rate_rad_s=0., weight_distance_s=0.)
params = dict(counts=shot(1j), photons=n, pilot_counts=shot(1), pilot_photons=n,
              differential_rad=0., alpha=.005, timing=timing,
              backgrounds=dict(signal=calibration, pilot=calibration))
out = integrated_pilot(**params)
assert abs(out["centers"][0]-1j) < out["errors"][0] < .001
assert integrated_pilot(**dict(params, pilot_counts=shot(0)))["status"] == "unresolved"

shift = n//100
offset = [[a+b for a, b in zip(args["counts"][0], (shift, -shift, -shift, shift))]]
drifting = dict(args, counts=offset, stable_dark=False, dark_change_counts=shift)
corrected = infer(**drifting)
wrong = infer(**dict(args, counts=offset))
assert abs(corrected["centers"][0]-(.4+.2j)) <= corrected["errors"][0]
assert abs(wrong["centers"][0]-(.4+.2j)) > wrong["errors"][0]
for bad in (dict(stable_dark=True), dict(dark_change_counts=-1), dict(dark_change_counts=float("nan")),
            dict(dark_change_counts=True)):
    try:
        infer(**dict(drifting, **bad))
    except ValueError:
        continue
    raise AssertionError(bad)
