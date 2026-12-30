"""Exact zero-span reduction and angular drift from independent powers."""
from cmath import exp
from os_photonics.probe_counts import pilot

photons = 10**14
target = .3+.4j


def counts(z, times):
    def pair(t, reference):
        e = (z*exp(2j*t)).conjugate()
        return [round(photons*abs(e+s*reference)**2/2)+10 for s in (1, -1)]
    return [pair(times[0], 1)+pair(times[1], 1j)]


args = dict(photons=photons, pilot_photons=photons, differential_rad=0, alpha=.005,
            counts=counts(target, [0, 0]), pilot_counts=counts(1, [0, 0]))
timing = dict(signal_half_s=0., pilot_half_s=0., midpoint_lag_s=0., max_rate_rad_s=2.)
assert pilot(**args) == pilot(**args, timing=timing)
for key in ("midpoint_lag_s", "pilot_half_s", "signal_half_s"):
    t = .0004
    signal = [-t, t] if key == "signal_half_s" else [0, 0]
    monitor = {"signal_half_s": [0, 0], "midpoint_lag_s": [t, t], "pilot_half_s": [-t, t]}[key]
    shifted = dict(args, counts=counts(target, signal), pilot_counts=counts(1, monitor))
    bad = pilot(**shifted)
    assert bad["status"] == "incompatible" or abs(bad["centers"][0]-target) > bad["errors"][0]
    result = pilot(**shifted, timing=dict(timing, **{key: t}))
    assert abs(result["centers"][0]-target) <= result["errors"][0]
for invalid in ({}, dict(timing, midpoint_lag_s=-1), dict(timing, max_rate_rad_s=float("nan"))):
    try:
        pilot(**args, timing=invalid)
    except ValueError:
        continue
    raise AssertionError(invalid)
