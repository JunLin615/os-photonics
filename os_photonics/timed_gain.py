"""Joint affine channel response, common AC multiplier and bounded exposure shifts."""
from collections import deque
from fractions import Fraction
from math import hypot, isfinite, nextafter, inf, pi

from .heat_windows import _prepare, _check


def _restrict(eta, calibrations):
    lo, hi = map(Fraction, eta)
    for slope, reading, error in calibrations:
        if not all(map(isfinite, (slope, reading, error))) or error < 0:
            raise ValueError("invalid calibration")
        s, y, e = map(Fraction, (slope, reading, error))
        if not s:
            if abs(y-1) > e:
                return None
            continue
        a, b = sorted(((y-1-e)/s, (y-1+e)/s))
        lo, hi = max(lo, a), min(hi, b)
    if lo > hi:
        return None
    a, b = float(lo), float(hi)
    return (nextafter(a, -inf) if a > lo else a, nextafter(b, inf) if b < hi else b)


def infer(*, frequency_Hz, channels, real, imag, eta, budget, calibrations=()):
    """AC gain is (x+i y)(1+s eta). Calibrations are [s, reading, hard error]."""
    f = float(frequency_Hz)
    box = tuple(tuple(map(float, pair)) for pair in (real, imag, eta))
    if (not 0 < f < inf or type(budget) is not int or budget < 1 or not channels
            or not all(-inf < lo <= hi < inf for lo, hi in box)):
        raise ValueError("use finite ordered intervals, channels and positive budget and frequency")
    data = [(_prepare(f, c), float(c["slope"])) for c in channels]
    if not all(isfinite(s) and min(1+s*t for t in box[2]) > 0 for _, s in data):
        raise ValueError("require positive channel gains throughout")
    observed = [tuple(map(float, row)) for row in calibrations]
    interval = _restrict(box[2], observed)
    if interval is None:
        return dict(status="incompatible", reason="calibration", boxes=0, pending=0)
    queue = deque([box[:2]+(interval,)])
    count = terminal = 0
    while queue and count < budget:
        box = queue.popleft()
        count += 1
        mid = [a/2+b/2 for a, b in box]
        dx, dy, dt = [max(m-a, b-m) for m, (a, b) in zip(mid, box)]
        c = complex(*mid[:2])
        t = mid[2]
        r = hypot(dx, dy)
        results = []
        for rows, slope in data:
            gain = 1+slope*t
            spread = gain*r+abs(slope)*dt*(abs(c)+r)
            if not isfinite(spread+gain*abs(c)):
                raise ArithmeticError("unresolved gain product")
            ok, fit = _check(rows, c*gain, spread, 2*pi*f)
            if not ok:
                break
            results.append(fit)
        else:
            if all(results) and _restrict((t, t), observed) is not None:
                return dict(status="witnessed", multiplier=mid[:2], eta=t, boxes=count,
                            channels=results)
            sensitivity = max(abs(s) for _, s in data)*(abs(c)+r)
            candidates = [(width, i) for i, width in enumerate((dx, dy, dt*sensitivity))
                          if box[i][0] < mid[i] < box[i][1] and width > 0]
            if not candidates:
                terminal += 1
                continue
            _, i = max(candidates)
            a, b = box[i]
            for part in ((a, mid[i]), (mid[i], b)):
                queue.append(box[:i]+(part,)+box[i+1:])
    pending = terminal+len(queue)
    return dict(status="unresolved" if pending else "incompatible", boxes=count, pending=pending)
