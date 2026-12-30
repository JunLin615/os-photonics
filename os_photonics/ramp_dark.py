"""Spectral ramp contrast with paired blocked counts and shared relative gain."""
from fractions import Fraction as F
from math import log
from .count_limits import _mean_interval
from .pupil_moment_counts import _net_share, _share
from .ramp_read import _geometry


def solve(*, source, kind, states, risk, bias_modes, independent, stationary,
          unsaturated, linear_poisson, gain_ratio, dark_factor, panels=1, gain_mode=None):
    """dark_factor bounds the bright/blocked background rate ratio per port."""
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
    alpha = risk/len(frames)
    ids = {frame["id"] for frame in frames}
    if gain_mode is None:
        gain_mode = dict.fromkeys(ids, 0)
    if set(gain_mode) != ids:
        raise ValueError("supply one gain coefficient per bright frame ID")
    slopes = [F(gain_mode[frame["id"]]) for frame in frames]
    if any(abs(s) >= g for s in slopes):
        raise ValueError("effective gain must remain positive")
    shares = []
    for frame in frames:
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
        p, q = _net_share(dict(zip(("T", "C"), frame["ports"])), off, alpha)
        shares.append((max(p, F(0)), min(q, F(1))))
    bias = F(0)
    for mode in bias_modes:
        if len(mode) != len(weights):
            raise ValueError("expected one bias per ramp")
        bias += abs(sum(w*F(x) for w, x in zip(weights, mode)))
    if any(p > q for p, q in shares):
        return dict(result, status="count_mismatch")
    if any(w and p == 0 and q == 1 for w, (p, q) in zip(weights, shares)):
        return dict(result, reason="net share unconstrained")
    bounds = []
    for i in range(panels):
        # Keep one shared color coefficient. If it is absent, retain
        # the original subdivision of the common baseline alone.
        if any(slopes):
            left, right = g, h
        else:
            left, right = g+(h-g)*i/panels, g+(h-g)*(i+1)/panels
        t = F(2*i, panels)-1
        low, high = -bias-rem, bias+rem
        for w, (p, q), s in zip(weights, shares, slopes):
            u, v = s*t, s*(t+F(2, panels))
            l, r = left+min(u,v), right+max(u,v)
            x, y = w*(2*_share(p, r)-1), w*(2*_share(q, l)-1)
            low += min(x, y)
            high += max(x, y)
        bounds.append((low, high))
    return dict(result, status="outer", bias_W=float(bias), curvature_W=float(rem),
                difference_W=[float(min(x for x, y in bounds)), float(max(y for x, y in bounds))])


if __name__ == "__main__":
    import json
    import sys

    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
