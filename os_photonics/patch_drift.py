"""Bidirectional phase-zero constraints for repeated probe groups."""
from fractions import Fraction as Q

from .film_loads import _finite
from .patch_fringe import _interval
from .patch_phase import _merge


def _intersect(first, second):
    i = j = 0
    out = []
    while i < len(first) and j < len(second):
        a, b = first[i]
        c, d = second[j]
        if max(a, c) <= min(b, d):
            out.append((max(a, c), min(b, d)))
        if b <= d:
            i += 1
        if d <= b:
            j += 1
    return out


def _condition(requests, raw, *, clock, times_s, max_rate_turns_s, shared_zero, max_pairs):
    if (not isinstance(clock, str) or not clock.strip() or set(times_s) != set(requests)
            or not all(map(_finite, times_s.values()))
            or not _finite(max_rate_turns_s) or max_rate_turns_s < 0
            or type(max_pairs) is not int or max_pairs < 1
            or len({row["wavelength_nm"] for row in requests.values()}) != 1):
        raise ValueError("need a common wavelength, clock, times, nonnegative drift and pair budget")
    report = dict(clock=clock, times_s=times_s, max_rate_turns_s=max_rate_turns_s)
    if shared_zero is not True:
        return dict(report, status="unresolved", reason="unverified shared phase zero")
    if any(v["status"] == "incompatible" for v in raw.values()):
        return dict(report, status="incompatible", reason="inconsistent single group")
    if any("combined_turns" not in v for v in raw.values()):
        return dict(report, status="unresolved", reason="missing phase regions")
    order = sorted(requests, key=times_s.get)
    wavelength = Q(requests[order[0]]["wavelength_nm"])/10**9
    phases, zeros = {}, {}
    for key in order:
        start, end = map(Q, requests[key]["prior_m"])
        lo, hi = map(Q, requests[key]["zero_turns"])
        phases[key] = _merge(tuple(map(Q, v)) for v in raw[key]["combined_turns"])
        zeros[key] = _merge((max(lo, a-end/wavelength), min(hi, b-start/wavelength))
                            for a, b in phases[key])
    # On a chain, every path to the left and every path to the right
    # ending at the same zero can be concatenated.
    for keys in (order, order[::-1]):
        for i, j in zip(keys, keys[1:]):
            drift = Q(max_rate_turns_s)*abs(Q(times_s[j])-Q(times_s[i]))
            allowed = _merge((a-drift, b+drift) for a, b in zeros[i])
            zeros[j] = _intersect(zeros[j], allowed)
            if not zeros[j]:
                return dict(report, status="incompatible", reason="no phase zero history")
    conditioned = {}
    for key in order:
        if len(zeros[key])*len(phases[key]) > max_pairs:
            return dict(report, status="unresolved", reason="phase and zero pair budget exceeded")
        start, end = map(Q, requests[key]["prior_m"])
        paths = _merge((max(start, (a-hi)*wavelength), min(end, (b-lo)*wavelength))
                       for a, b in phases[key] for lo, hi in zeros[key])
        # Never expand the standalone projection due to intermediate rounding.
        paths = _intersect(paths, [tuple(map(Q, pair)) for pair in raw[key]["regions_m"]])
        regions = [_interval(a, b) for a, b in paths]
        prior = list(requests[key]["prior_m"])
        status = "unresolved" if regions == [prior] and start < end else "bounded"
        conditioned[key] = dict(status=status, regions_m=regions,
                                zero_turns=[_interval(a, b) for a, b in zeros[key]])
    return dict(report, status="conditioned", groups=conditioned)
