"""Lipschitz detector gains in two frame schedules. #7 8237445251."""
from fractions import Fraction as F
import json
import numpy as np
from pupil_moment_counts import calibration, capture, check, solve, ctx


def study():
    with ctx.workprec(112):
        model = calibration()
    for level in (10**10, 10**12):
        for order in ([0, 1, 2, 3, 4, 5, 6, 7], [0, 4, 1, 5, 2, 6, 3, 7]):
            times = {"m"+str(i): j for j, i in enumerate(order)}
            for drift in (False, True):
                args = capture(model, level, 1000)
                actual = {}
                if drift:
                    rng = np.random.default_rng(1702)
                    for row, m in zip(args["frames"], model["moments"]):
                        t = times[row["id"]]
                        g = 1.001 if t%2 else .999
                        actual[row["id"]] = g
                        row["T"] = int(rng.poisson(level*g*(1+float(F(m)))/2+300))
                previous = None
                for rate in (0, 1, 10, 50, 100, 500, 2000):
                    report = solve(**args, outward=True, times_s=times, gain_rate_per_s=rate*1e-6)
                    if not rate:
                        control = solve(**args, outward=True, common_gain=True)
                        assert report.get("power_W") == control.get("power_W")
                    if rate == 2000:
                        control = solve(**args, outward=True)
                        assert report["power_W"] == control["power_W"]
                    compatible = report["status"] == "outer_only"
                    within, covered = False, False
                    if compatible:
                        a, b = report["power_W"]
                        within = a > 0 and b-a < 1e-4
                        covered = all(l <= float(F(m)) <= h for (l, h), m in
                                      zip(report["observed"], model["moments"]))
                        if previous:
                            assert a <= previous[0]+1e-15 and b >= previous[1]-1e-15
                        previous = a, b
                    if not drift or rate == 2000:
                        check(report)
                        for key, (l, h) in report["gain_bounds"].items():
                            assert l <= actual.get(key, 1) <= h
                    yield dict(level=level, times=times, drift=drift, rate=rate,
                               status=report["status"], power_W=report.get("power_W"),
                               within=within, covered=covered)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False), flush=True)
