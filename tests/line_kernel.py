"""Analytic point, uniform and shifted cubic controls for a spectral kernel."""
from flint import arb, ctx
from os_photonics.line_monitor import blurred_moments

# Point t=1/2 mixed with independent U uniform on [-1,1].
source = dict(normalized_mean=[.5]*2, second=[.25]*2, third=[.125]*2)
with ctx.workprec(224):
    for bounds in ([".25", ".25"], [".2", ".3"], [0, 1]):
        fit = blurred_moments(source, bounds)
        lo, hi = -arb(1)/4+arb(3)/8, arb(1)/4+arb(3)/8
        for k, key in enumerate(("normalized_mean", "second", "third"), 1):
            average = (hi**(k+1)-lo**(k+1))/((k+1)*(hi-lo))
            assert fit[key][0] < average < fit[key][1]
    fit = blurred_moments(source, [1, 1])
    assert fit["second"][0] < arb(1)/3 < fit["second"][1]
    assert fit["mean_limit"] < 1e-10 and max(map(abs, fit["third"])) < 1e-10
    for bad in ([".25", ".249"], ["-.1", ".1"], [0, 2], [1]):
        try:
            blurred_moments(source, bad)
        except ValueError:
            continue
        raise AssertionError(bad)

# t = ±1/2 with equal probabilities, U conditional on t restricted to
# [0,1] or [-1,0], respectively. Third and first moments vanish after
# pooling, but E[t U]=1/4 contributes to the second moment.
with ctx.workprec(224):
    symmetric = dict(normalized_mean=[0, 0], second=[.25]*2, third=[0, 0])
    fit = blurred_moments(symmetric, [".5"]*2, [".5", 0, ".25"])
    second = arb(1)/16 + arb(1)/12 + arb(1)/8
    assert fit["second"][0] < second < fit["second"][1]
    assert blurred_moments(symmetric, [".5"]*2)["second"][1] < second
    for bad in ([0, 0], [0, "-.01", 0]):
        try:
            blurred_moments(symmetric, [".5"]*2, bad)
        except ValueError:
            continue
        raise AssertionError(bad)
