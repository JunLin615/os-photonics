"""Fixed Poisson family for target analyzer, darks, equal split and pilot."""
import json
import math
import sys
from fractions import Fraction

from .count_limits import _mean_interval
from .pupil_analyzer import solve as optical
from .pupil_budget import _span
from .sector_pupil import _number


def prepare(*, source, kind, dark, equal, frames, stationary, simultaneous, unsaturated,
            linear_poisson, alpha):
    """Prepare one stationary analyzer request with a shared equal-share calibration."""
    if not isinstance(source, str) or not source.strip() or kind not in ("measured", "synthetic"):
        raise ValueError("declare target provenance and kind")
    if not 1e-12 <= _number(alpha) < 1 or not isinstance(frames, list) or not 2 <= len(frames) <= 7:
        raise ValueError("require a fixed family risk and 2–7 target frames")
    report = dict(source=source, kind=kind, alpha=alpha)
    if any(flag is not True for flag in (stationary, simultaneous, unsaturated, linear_poisson)):
        return dict(report, status="unresolved", reason="target timing, flux, response or clipping")
    ratio = _number(dark["duration_ratio"])
    if not 1e-9 <= ratio <= 1e9:
        raise ValueError("require positive blocked to science duration ratio in [1e-9,1e9]")
    risk = math.log(4*(len(frames)+2)/alpha)
    intervals, ids = [], set()
    for i, row in enumerate([dark, equal, *frames]):
        fields = {"id", "T", "C"}
        if i == 0:
            fields.add("duration_ratio")
        elif i > 1:
            fields.update(("analyzer_quv", "split"))
        if set(row) != fields:
            raise ValueError("unexpected or missing analyzer fields")
        name = row["id"]
        if not isinstance(name, str) or not name.strip() or name in ids:
            raise ValueError("provide distinct analyzer frame names")
        ids.add(name)
        limits = {}
        for key in ("T", "C"):
            count = row[key]
            if type(count) is not int or not 0 <= count <= 10**12:
                raise ValueError("expected raw Poisson integer")
            limits[key] = _span([Fraction(x)/(ratio if not i else 1) for x in
                                 _mean_interval(count, risk)])
        intervals.append(limits)
    report.update(intervals=intervals, frame_ids=[r["id"] for r in [dark, equal, *frames]])
    if {f["split"] for f in frames} != {"fit", "holdout"}:
        raise ValueError("provide both science splits")
    request = dict(source=source, readings=[dict(intervals[1], split="fit", saturated=False,
                                                 analyzer_quv=[0, 0, 0])])
    for key in ("T", "C"):
        a, b = map(_number, intervals[0][key])
        c, d = map(_number, intervals[1][key])
        if d <= a:
            return dict(report, status="incompatible", reason="no positive full signal", channel=key)
        if c <= b:
            return dict(report, status="unresolved", reason="no positive calibration floor", channel=key)
        request["dark_"+key] = intervals[0][key]
        request["full_"+key] = _span([2*(c-b), 2*(d-a)])
    for row, limits in zip(frames, intervals[2:]):
        request["readings"].append(dict(limits, saturated=False, split=row["split"],
                                         analyzer_quv=row["analyzer_quv"]))
    return dict(report, request=request, status="prepared")


def solve(*, alpha, analyzer, observation, **options):
    """Spend half the fixed family risk on each detector pair."""
    if "alpha" in observation or "alpha" in analyzer or not 2e-12 <= _number(alpha) < 1:
        raise ValueError("supply one family risk in [2e-12,1)")
    target = prepare(**analyzer, alpha=alpha/2)
    report = dict(alpha=alpha, target=target, pilot_kind=observation["kind"])
    if target["status"] != "prepared":
        return dict(report, status=target["status"])
    result = optical(**options, observation=dict(observation, alpha=alpha/2),
                     analyzer=target["request"])
    return dict(report, status=result["status"], result=result)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
