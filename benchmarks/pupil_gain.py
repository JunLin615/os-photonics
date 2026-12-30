"""Shared ratio gain from the fixed core normalization. #7 8237410396."""
import json
from pupil_moment_counts import calibration, capture, check, solve, ctx


def study():
    with ctx.workprec(112):
        model = calibration()
    for level in (10**6, 10**8, 10**10, 10**12):
        for ppm in (0, 10, 100, 1000):
            args = capture(model, level, ppm)
            for outward in (False, True):
                for shared in (False, True):
                    row = solve(**args, common_gain=shared, outward=outward)
                    check(row)
                    lo, hi = row["power_W"]
                    if shared:
                        g, h = row["common_gain"]
                        assert g <= 1 <= h
                        assert previous[0] <= lo <= hi <= previous[1]
                    else:
                        previous = lo, hi
                    yield dict(level=level, ppm=ppm, shared=shared, outward=outward,
                               gain=row.get("common_gain"), power_W=[lo, hi],
                               within=lo > 0 and hi-lo < 1e-4)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False), flush=True)
