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
