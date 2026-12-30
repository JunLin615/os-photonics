"""Spectral ramp contrast with paired blocked counts and shared relative gain."""
from fractions import Fraction as F
from math import log
from .count_limits import _mean_interval
from .pupil_moment_counts import _net_share, _share
from .ramp_read import _geometry


def _gain_region(g, h, references, shares):
    """Project strips for g+s*t onto t and retain their boundary lines."""
    lower, upper = [(g, F(0))], [(h, F(0))]
    for row, (p, q) in zip(references, shares):
        a, b = map(F, row["plus_share"])
        s = F(row["gain_coefficient"])
        if not 0 < a <= b < 1 or abs(s) >= g:
            raise ValueError("invalid standard share or gain coefficient")
        # Invert the odds of the measured plus fraction using both
        # endpoints of the independent reference share.
        if p == 1 or q == 0:
            return None
        lower.append((p*(1-b)/((1-p)*b), -s))
        if q < 1:
            upper.append((q*(1-a)/((1-q)*a), -s))
    left, right = F(-1), F(1)
    for a, s in lower:
        for b, r in upper:
            if s > r:
                right = min(right, (b-a)/(s-r))
            elif s < r:
                left = max(left, (b-a)/(s-r))
            elif a > b:
                return None
    if left > right:
        return None
    # All extrema of the envelopes occur at endpoints or line crossings.
    knots = set()
    for lines in (lower, upper):
        for i, (a, s) in enumerate(lines):
            for b, r in lines[:i]:
                if s != r:
                    knots.add((b-a)/(s-r))
    return left, right, lower, upper, knots


def _vertices(region, i, panels):
    a, b, lower, upper, knots = region
    l, r = a+(b-a)*i/panels, a+(b-a)*(i+1)/panels
    for t in {l, r} | {x for x in knots if l < x < r}:
        yield t, max(c+s*t for c,s in lower), min(c+s*t for c,s in upper)


def solve(*, source, kind, states, risk, bias_modes, independent, stationary,
          unsaturated, linear_poisson, gain_ratio, dark_factor, panels=1, gain_mode=None,
          references=(), share_calibration=False):
    """dark_factor bounds the bright/blocked background rate ratio per port."""
    if type(share_calibration) is not bool:
        raise ValueError("share_calibration must be boolean")
    if not isinstance(source, str) or not source.strip() or kind not in ("synthetic", "measured"):
        raise ValueError("provide a source and origin")
    result = dict(status="unresolved", difference_W=None, source=source, kind=kind, risk=risk)
    if not all(flag is True for flag in (independent, stationary, unsaturated, linear_poisson)):
        return dict(result, reason="Poisson assumptions unavailable")
    g, h = map(F, gain_ratio)
    a, b = map(F, dark_factor)
    if (not 0 < g <= h or not 0 <= a <= b or not 1e-12 <= risk < 1
            or type(panels) is not int or not 1 <= panels <= 1024):
        raise ValueError("invalid gain, drift, risk or panels")
    weights, frames, rem = _geometry(states)
    alpha = risk/(len(frames)+len(references))
    ids = {frame["id"] for frame in frames}
    if gain_mode is None:
        gain_mode = dict.fromkeys(ids, 0)
    if set(gain_mode) != ids:
        raise ValueError("supply one gain coefficient per bright frame ID")
    slopes = [F(gain_mode[frame["id"]]) for frame in frames]
    if any(abs(s) >= g for s in slopes):
        raise ValueError("effective gain must remain positive")
    for row in references:
        if not isinstance(row["id"], str) or not row["id"].strip() or row["id"] in ids:
            raise ValueError("need distinct reference frame IDs")
        ids.add(row["id"])
    shares, calibrated = [], []
    for frame in frames+list(references):
        dark = frame["dark"]
        name, ratio = dark["id"], F(dark["duration_ratio"])
        if not isinstance(name, str) or not name.strip() or name in ids or ratio <= 0:
            raise ValueError("need distinct blocked exposures and positive duration ratios")
        ids.add(name)
        for row in (frame, dark):
            if len(row["ports"]) != 2 or any(type(x) is not int or not 0 <= x <= 10**12
                                            for x in row["ports"]):
                raise ValueError("expected raw counts in [0, 1e12]")
        off = {}
        for key, x in zip(("T", "C"), dark["ports"]):
            lo, hi = _mean_interval(x, log(16/alpha))
            off[key] = (F(lo)*a/ratio, F(hi)*b/ratio)
        monitored = "signal_mean" in frame
        budget = alpha/2 if monitored else alpha
        p, q = _net_share(dict(zip(("T", "C"), frame["ports"])), off, budget)
        if monitored:
            low, high = map(F, frame["signal_mean"])
            if not 0 < low <= high:
                raise ValueError("expected positive calibrated signal means")
            # No extra dark event is required. Reuse its simultaneous
            # interval to bound the fraction in the minus channel.
            left, right = _mean_interval(frame["ports"][1], log(4/alpha))
            net_low, net_high = F(left)-off["C"][1], F(right)-off["C"][0]
            calibrated.append((1-net_high/low, 1-max(F(0), net_low)/high))
        else:
            calibrated.append((F(0), F(1)))
        shares.append((max(p, F(0)), min(q, F(1))))
    bias = F(0)
    for mode in bias_modes:
        if len(mode) != len(weights):
            raise ValueError("expected one bias per ramp")
        bias += abs(sum(w*F(x) for w, x in zip(weights, mode)))
    if any(p > q for p, q in shares):
        return dict(result, status="count_mismatch")
    if any(w and p == 0 and q == 1 and l <= 0 and r >= 1
           for w, (p, q), (l, r) in zip(weights, shares, calibrated)):
        return dict(result, reason="net share unconstrained")
    standards = []
    constraints = list(shares[len(frames):])
    if references:
        for row, (l, r) in zip(references, calibrated[len(frames):]):
            u, v = map(F, row["plus_share"])
            if not 0 < u <= v < 1:
                raise ValueError("invalid reference share")
            if max(l,u) > min(r,v):
                return dict(result, status="reference_mismatch")
            standards.append(dict(row, plus_share=(max(l,u), min(r,v))))
    if share_calibration:
        # Reuse the same count events. Their joint coverage already
        # holds, so adding necessary gain conditions needs no new risk.
        for s, (l, r), interval in zip(slopes, calibrated, shares):
            if 0 < l <= r < 1:
                standards.append(dict(gain_coefficient=s, plus_share=(l, r)))
                constraints.append(interval)
    if standards:
        region = _gain_region(g, h, standards, constraints)
        if region is None:
            return dict(result, status="calibration_mismatch" if len(standards) > len(references)
                        else "reference_mismatch")
        result["mode_interval"] = list(map(float, region[:2]))
        shares = shares[:len(frames)]
    bounds = []
    for i in range(panels):
        # Keep one shared color coefficient. If it is absent, retain
        # the original subdivision of the common baseline alone.
        if standards:
            vertices = list(_vertices(region, i, panels))
        elif any(slopes):
            left, right = g, h
        else:
            left, right = g+(h-g)*i/panels, g+(h-g)*(i+1)/panels
        t = F(2*i, panels)-1
        low, high = -bias-rem, bias+rem
        for w, (p, q), s, (a, b) in zip(weights, shares, slopes, calibrated):
            if standards:
                l = min(c+s*z for z,c,d in vertices)
                r = max(d+s*z for z,c,d in vertices)
            else:
                u, v = s*t, s*(t+F(2, panels))
                l, r = left+min(u,v), right+max(u,v)
            bottom, top = max(a, _share(p, r)), min(b, _share(q, l))
            if bottom > top:
                break
            x, y = w*(2*bottom-1), w*(2*top-1)
            low += min(x, y)
            high += max(x, y)
        else:
            bounds.append((low, high))
    if not bounds:
        return dict(result, status="count_mismatch")
    return dict(result, status="outer", bias_W=float(bias), curvature_W=float(rem),
                difference_W=[float(min(x for x, y in bounds)), float(max(y for x, y in bounds))])


if __name__ == "__main__":
    import json
    import sys

    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
