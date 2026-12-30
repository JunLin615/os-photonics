"""Independent interval elimination and a coupled calibration conflict."""
from os_photonics.port_counts import infer

form = dict(coefficients=[.5, .5, 0, 0], error=0)
case = dict(source="synthetic stable detector", kind="synthetic", dark=1000, full=101000,
            signals=[dict(form, count=51000)], objective=form, alpha=.05,
            stationary=True, equal_duration=True, linear_poisson=True, unsaturated=True)
out = infer(**case)
d, f, s = out["mean_intervals"]
lo, hi = out["interval"]
assert abs(lo-(s[0]-d[1])/(f[1]-d[1])) < 1e-12
assert abs(hi-(s[1]-d[0])/(f[0]-d[0])) < 1e-12
two = dict(case, signals=[dict(form, count=v) for v in (49900, 52100)])
assert infer(**two)["status"] == "incompatible"
assert infer(**two, shared=False)["status"] == "bounded"
assert infer(**dict(case, full=1001))["status"] == "unresolved"
assert infer(**dict(case, full=0))["status"] == "incompatible"

# Equal and opposite offsets cancel in the sum. At each endpoint
# the required offset lies strictly inside the allowed drift range.
paired = dict(case, signals=[dict(form, count=v) for v in (41000, 61000)])
out = infer(**paired, drift=[-.2, .2])
d, f, a, b = out["mean_intervals"]
lo, hi = out["interval"]
assert abs(lo-((a[0]+b[0])/2-d[1])/(f[1]-d[1])) < 1e-12
assert abs(hi-((a[1]+b[1])/2-d[0])/(f[0]-d[0])) < 1e-12
assert infer(**paired, drift=[.2, .2])["status"] == "incompatible"
assert infer(**paired, drift=[-.02, .02])["status"] == "incompatible"
assert infer(**case, drift=[0])["interval"] == infer(**case)["interval"]
for drift in ([], [True], [float("nan")]):
    try:
        infer(**case, drift=drift)
    except ValueError:
        continue
    raise AssertionError(drift)

# The first count restricts x. Two independent absolute readings
# of y and z each fit but their joint state lies outside the ball.
extra = [dict(coefficients=c, interval=[.75, .8], error=0)
         for c in ([0, 0, 1, 0], [0, 0, 0, 1])]
for row in extra:
    assert infer(**paired, drift=[-.2, .2], observations=[row])["status"] == "bounded"
assert infer(**paired, drift=[-.2, .2], observations=extra)["status"] == "incompatible"
assert infer(**case, observations=[dict(form, interval=[.8, .9])])["status"] == "incompatible"

for shared, drift in ((True, [-.2, .2]), (False, None)):
    data = paired if shared else two
    fit = infer(**data, shared=shared, drift=drift, witness=True)
    for key in ("lower", "upper"):
        endpoint = fit[key]
        x = endpoint["state"][0]
        assert len(endpoint["calibrations"]) == (1 if shared else 2)
        for i, c in enumerate(endpoint["calibrations"]):
            assert abs(c["means"][0]-c["dark"]) < 1e-8
            assert abs(c["means"][1]-c["dark"]-c["gain"]) < 1e-8
            for k, mean in enumerate(c["means"][2:]):
                signal = .5+.5*x+(drift[k]*c["xi"] if shared else 0)
                assert abs(mean-c["dark"]-c["gain"]*signal) < 1e-8
                a, b = fit["mean_intervals"][2+i+k]
                assert a <= mean <= b

# An uncertain multiplier on one nonnegative row has exact endpoints.
# For two equal rows and the same slope, independent factors fit the
# mismatch but no common factor does.
base = infer(**case)
tilt = infer(**case, gain_slopes=[.1])
assert tilt["status"] == "outer_bound"
for estimated, nominal, factor in zip(tilt["interval"], base["interval"], (1.1, .9)):
    assert abs(estimated-nominal/factor) < 1e-12
assert infer(**paired, gain_slopes=[.3, .3])["status"] == "outer_bound"
assert infer(**paired, gain_slopes=[.3, .3], segments=8)["status"] == "incompatible"
opposite = infer(**paired, gain_slopes=[-.3, .3], segments=8)
assert 0.5 > opposite["interval"][0] and 0.5 < opposite["interval"][1]
assert 6 in opposite["active"]
for args in (dict(gain_slopes=[1.]), dict(gain_slopes=[.1], witness=True),
             dict(steps=0), dict(segments=2)):
    try:
        infer(**case, **args)
    except ValueError:
        continue
    raise AssertionError(args)

# A coarse outer box is compatible but its midpoint is impossible.
assert infer(**paired, gain_slopes=[.3, .3], midpoints=True)["midpoints"]["status"] == "unresolved"
points = infer(**paired, gain_slopes=[-.3, .3], segments=8, midpoints=True)
sample = points["midpoints"]
assert sample["status"] == "witnessed"
for side in ("lower", "upper"):
    c, = sample[side]["calibrations"]
    assert c["segment"] in sample["indices"] and abs(c["eta"]) <= 1
    for i, slope in enumerate([-.3, .3]):
        actual = (c["means"][i+2]-c["dark"])/c["gain"]
        assert abs(actual-c["nominal"]*(1+slope*c["eta"])) < 1e-12
assert min(sample["gaps"]) >= 0
