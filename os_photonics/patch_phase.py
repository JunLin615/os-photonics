"""Signed OPD regions from paired, phase-stepped on/off probe counts."""
from fractions import Fraction as Q
from math import ceil, floor, isqrt, log
import json
import sys

from .count_limits import _mean_interval
from .film_loads import _finite, _vector
from .patch_fringe import _interval, _sin_pi


def _net(frame, threshold):
    if set(frame) != {"count", "dark_count", "duration_ratio"}:
        raise ValueError("expected an illuminated count, dark count and exposure ratio")
    n, d, r = frame["count"], frame["dark_count"], frame["duration_ratio"]
    if (not _finite(r) or not 1e-9 <= r <= 1e9 or
            any(type(v) is not int or not 0 <= v <= 10**12 for v in (n, d))):
        raise ValueError("need raw counts and positive dark/on duration ratio")
    a, b = map(Q, _mean_interval(n, threshold))
    c, e = map(Q, _mean_interval(d, threshold))
    return max(Q(0), a-e/Q(r)), b-c/Q(r)


def _inverse(p, upper):
    # Invert the monotone half period by dyadic subdivision.
    if p in (0, Q(1, 2), 1):
        return p/2
    lo, hi = Q(0), Q(1, 2)
    for _ in range(64):
        mid = (lo+hi)/2
        a, b = _sin_pi(mid)
        if b*b < p:
            lo = mid
        elif a*a > p:
            hi = mid
        else:
            # For u,v in [0,1/2], the difference of their squared
            # sines is at least 4 |u-v|² in magnitude (product identity).
            width = b*b-a*a
            radius = Q(isqrt(ceil(width*2**128))+1, 2**65)
            lo, hi = max(lo, mid-radius), min(hi, mid+radius)
            break
    return hi if upper else lo


def _merge(pairs):
    output = []
    for a, b in sorted(pairs):
        if a > b:
            continue
        if output and output[-1][1] >= a:
            output[-1][1] = max(output[-1][1], b)
        else:
            output.append([a, b])
    return output


def _restrict(regions, bias, lo, hi, budget):
    left, right = _inverse(lo, False), _inverse(hi, True)
    if left == 0 and right == Q(1, 2):
        return regions
    pairs = []
    for start, end in regions:
        for a, b in ((left, right), (-right, -left)):
            first, last = ceil(start+bias-b), floor(end+bias-a)
            if len(pairs)+last-first+1 > budget:
                return None
            pairs.extend((max(start, a+i-bias), min(end, b+i-bias))
                         for i in range(first, last+1))
    return _merge(pairs)


def solve(*, source, kind, wavelength_nm, prior_m, zero_turns, frames, alpha, max_arcs,
          stationary, simultaneous, unsaturated, linear_poisson, stable_background):
    """Intersect phase unions before projecting away one common zero shift."""
    if (not isinstance(source, str) or not source.strip() or kind not in ("synthetic", "measured")
            or not _finite(wavelength_nm) or wavelength_nm <= 0 or not _finite(alpha)
            or not 1e-12 <= alpha < 1 or not isinstance(frames, list) or not frames
            or type(max_arcs) is not int or max_arcs < 1
            or any(not _vector(v, 2) or v[0] > v[1] for v in (prior_m, zero_turns))):
        raise ValueError("need labeled fixed counts, positive wavelength, risk, limits and arc budget")
    report = dict(source=source, kind=kind, alpha=alpha, prior_m=prior_m, steps=[])
    flags = stationary, simultaneous, unsaturated, linear_poisson, stable_background
    if not all(x is True for x in flags):
        return dict(report, status="unresolved", reason="unverified acquisition assumptions")
    wavelength = Q(wavelength_nm)/10**9
    start, end = map(Q, prior_m)
    z0, z1 = map(Q, zero_turns)
    full = [(start/wavelength+z0, end/wavelength+z1)]
    common = full
    threshold = log(8*len(frames)/alpha)

    def project(arcs):
        paths = _merge((max(start, (a-z1)*wavelength), min(end, (b-z0)*wavelength))
                       for a, b in arcs)
        return [_interval(a, b) for a, b in paths]

    for row in frames:
        bias, ratio, visibility = row["bias_turns"], row["response_ratio"], row["visibility"]
        if (not _finite(bias) or any(not _vector(p, 2) or not 0 < p[0] <= p[1]
                                    for p in (ratio, visibility)) or visibility[1] > 1):
            raise ValueError("need phase bias, positive difference/sum response and visibility in (0,1]")
        a, b = _net(row["difference"], threshold)
        c, d = _net(row["sum"], threshold)
        if min(b, d) < 0 or b+d <= 0:
            return dict(report, status="incompatible", reason="no positive net light")
        # p = D/(D + response_ratio*S). Avoid dividing by a dark channel.
        low = a/(a+Q(ratio[1])*d) if d else Q(1)
        high = b/(b+Q(ratio[0])*c) if b else Q(0)
        half = Q(1, 2)
        values = [half+(p-half)/Q(v) for p in (low, high) for v in visibility]
        lo, hi = max(Q(0), min(values)), min(Q(1), max(values))
        if lo > hi:
            return dict(report, status="incompatible", reason="visibility and count limits")
        step = _restrict(full, Q(bias), lo, hi, max_arcs)
        common = _restrict(common, Q(bias), lo, hi, max_arcs)
        if step is None or common is None:
            return dict(report, status="unresolved", reason="arc budget exceeded")
        report["steps"].append(dict(bias_turns=bias, difference_fraction=_interval(low, high),
                                    regions_m=project(step)))
    regions = project(common)
    status = "incompatible" if not common else "bounded"
    if regions == [list(prior_m)] and start < end:
        status = "unresolved"
    return dict(report, status=status, regions_m=regions,
                combined_turns=[_interval(a, b) for a, b in common])


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
