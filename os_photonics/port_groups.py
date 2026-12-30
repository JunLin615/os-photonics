"""Correlated multiplicative drift across independently calibrated port groups."""
import json
import math
import sys
from fractions import Fraction

from .analyzer_state import _ZERO
from .count_limits import _mean_interval
from .port_counts import _group, _gain_box, _feasibility, _samples
from .port_state import _form, _number, _observation_cuts, _optimize, _outward


def _data(group, threshold):
    frames = group["signals"]
    counts = [group["dark"], group["full"]]+[row["count"] for row in frames]
    if any(type(n) is not int or not 0 <= n <= 10**12 for n in counts):
        raise ValueError("expected raw integer counts through 10^12")
    means = [_mean_interval(n, threshold) for n in counts]
    intervals = [tuple(map(Fraction, row)) for row in means]
    zero = Fraction(0)
    forms = [(Fraction(i), _ZERO, zero) for i in (0, 1)]
    slopes, drift = [zero]*2, [zero]*2
    for row in frames:
        c = _number(row["slope"])
        if abs(c) >= 1:
            raise ValueError("gain slope must be below unity in magnitude")
        slopes.append(c)
        drift.append(_number(row.get("drift", 0)))
        forms.append(_form(row))
    return means, intervals, forms, slopes, drift if any(drift) else None


def _test(data, lo, hi, planes):
    tests = []
    for _, intervals, forms, slopes, drift in data:
        # Errors are specified BEFORE the gain multiplier. Enclose
        # their product using its largest positive factor on the box.
        scaled = [(a, u, e*max(1+c*lo, 1+c*hi))
                  for (a, u, e), c in zip(forms, slopes)]
        lower, upper = _gain_box(scaled, slopes, lo, hi)
        tests.append(_group(intervals, upper, planes, drift, lower))

    def separate(state, record=None):
        for test in tests:
            violation = test(state, record)
            if violation is not None:
                return violation
        return None
    return separate, _feasibility(tests, planes)


def _window(data):
    """Exact eta projection of all state-independent exposures.

    After eliminating each group's calibration variables, intersect
    separating half-lines until both endpoints satisfy every group.
    """
    lo, hi = Fraction(-1), Fraction(1)
    for _, intervals, forms, slopes, drift in data:
        ids = [i for i, (_, u, _) in enumerate(forms) if u == _ZERO]
        if len(ids) == 2:
            continue

        def affine(i, sign):
            # (a ± e)(1+c eta) is affine because a is constant.
            a, _, e = forms[i]
            value = a+sign*e
            return value, (value*slopes[i], *_ZERO[1:]), Fraction(0)

        cuts = []
        test = _group([intervals[i] for i in ids], [affine(i, 1) for i in ids], cuts,
                      None if drift is None else [drift[i] for i in ids],
                      [affine(i, -1) for i in ids])
        while True:
            for (c, _, _), b in cuts:
                if c > 0:
                    hi = min(hi, b/c)
                elif c < 0:
                    lo = max(lo, b/c)
                elif b < 0:
                    return None
            if lo > hi:
                return None
            cuts = [cut for eta in (lo, hi) if (cut := test((eta, *_ZERO[1:]))) is not None]
            if not cuts:
                break
    return lo, hi


def infer(*, source, kind, groups, objective, alpha, stationary, equal_duration,
          linear_poisson, unsaturated, observations=(), segments=16, steps=48, endpoints=False, calibrate=False):
    """One normalized port state and eta across all exposure groups.

    Each group has independent gain, dark and xi. Signal prediction in
    units of that group's full scale is (1+slope*eta)*(form+error)+drift*xi.
    Calibrated extra frames can use constant forms. Mean intervals apply
    a single union bound over all supplied counts.
    """
    if (not isinstance(source, str) or not source.strip() or kind not in ("synthetic", "measured")
            or not all(flag is True for flag in (stationary, equal_duration, linear_poisson, unsaturated))
            or type(calibrate) is not bool or type(endpoints) is not bool or not 1e-12 <= alpha < 1 or type(segments) is not int or segments < 1
            or type(steps) is not int or steps < 1 or not isinstance(groups, list) or not groups
            or any(not isinstance(g["signals"], list) or not g["signals"] for g in groups)):
        raise ValueError("declare stable counting conditions, risk, positive budgets and signal groups")
    total = sum(2+len(g["signals"]) for g in groups)
    threshold = math.log(2*total/alpha)
    data = [_data(g, threshold) for g in groups]
    means = [row[0] for row in data]
    report = dict(source=source, kind=kind, alpha=alpha, mean_intervals=means, segments=segments)
    cuts = _observation_cuts(observations)
    _form(objective)
    if any(m[1][1] <= m[0][0] for m in means):
        return dict(report, status="incompatible")
    if any(m[1][0] <= m[0][1] for m in means):
        return dict(report, status="unresolved", reason="unit and dark intervals overlap")

    left, right = Fraction(-1), Fraction(1)
    if calibrate:
        window = _window(data)
        if window is None:
            return dict(report, status="incompatible", calibration_window=None, active=[])
        left, right = window
        report["calibration_window"] = [_outward(left, -1), _outward(right, 1)]
    active, checks, inner = [], [], []
    knots = {}

    def sample_at(i, eta, target):
        constraints = cuts.copy()
        test, sample = _test(data, eta, eta, constraints)
        if sample([]) is not None:
            target.append((i, eta, constraints, test, sample))

    for i in range(segments if left < right else 1):
        lo = left+(right-left)*i/segments
        hi = left+(right-left)*(i+1)/segments
        _, check = _test(data, lo, hi, cuts.copy())
        if check([]) is None:
            continue
        active.append(i)
        checks.append(check)
        sample_at(i, (lo+hi)/2, inner)
        if endpoints:
            for knot in (lo, hi):
                knots.setdefault(knot, i)

    def union(extra):
        for check in checks:
            state = check(extra)
            if state is not None:
                return state
        return None

    out = _optimize(union, objective, steps)
    if checks:
        out["status"] = "outer_bound"
        out["midpoints"] = _samples(inner, objective, steps, out["interval"])
        if endpoints:
            for eta, i in knots.items():
                sample_at(i, eta, inner)
            out["samples"] = _samples(inner, objective, steps, out["interval"])
            out["samples"]["indices"] = sorted(set(out["samples"]["indices"]))
        for name in ("midpoints", "samples"):
            if name not in out:
                continue
            _unscale(out[name], groups)
    return dict(report, active=active, **out)


def _unscale(samples, groups):
    if samples["status"] == "witnessed":
        for side in ("lower", "upper"):
            records = samples[side]["calibrations"]
            for group, record in zip(groups, records):
                eta = records[0]["eta"]
                record.update(segment=records[0]["segment"], eta=eta)
                record["response_errors"] = [
                    err/(1+row["slope"]*eta)
                    for err, row in zip(record.pop("errors")[2:], group["signals"])]


if __name__ == "__main__":
    print(json.dumps(infer(**json.load(sys.stdin)), allow_nan=False))
