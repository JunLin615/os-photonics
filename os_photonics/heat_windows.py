"""Compatibility of single-tone temperature averages under independent timing shifts."""
from collections import deque
from math import atan2, cos, hypot, isfinite, pi, sin, ulp
import cmath


def _extrema(z, half):
    # cos(phase + shift) has an interior maximum at zero and minimum
    # at ±pi on the wrapped interval. Return attaining phase shifts.
    phase = atan2(z.imag, z.real)
    choices = [-half, half]
    for t in (-pi, 0., pi):
        if -half <= t-phase <= half:
            choices.append(t-phase)
    pairs = [(z.real*cos(x)-z.imag*sin(x), x) for x in choices]
    return min(pairs), max(pairs)


def _prepare(f, channel):
    z = complex(*channel["phasor_K"])
    if not isfinite(abs(z)) or not channel["frames"]:
        raise ValueError("expected a finite temperature phasor and exposure rows")
    frames = []
    for row in channel["frames"]:
        start, end, mean, error, shift = map(float, row)
        if not all(map(isfinite, (start, end, mean, error, shift))) or end < start or min(error, shift) < 0:
            raise ValueError("use ordered windows and nonnegative uncertainties")
        width = f*(end-start)
        t = pi*width
        gain = 1. if t == 0 else (0. if width.is_integer() else sin(t)/t)
        v = z*gain*cmath.exp(1j*pi*f*(start+end))
        half = 2*pi*min(.5, f*shift)
        frames.append((v, mean, error, half))
    return frames


def _check(frames, center, radius, omega):
    low, high = -float("inf"), float("inf")
    rows = []
    for v, mean, error, half in frames:
        z = v*center
        (a, l), (b, h) = _extrema(z, half)
        guard = 128*ulp(max(abs(mean), abs(z), error, 1.))
        spread = radius*abs(v)+guard
        low, high = max(low, mean-error-b-spread), min(high, mean+error-a+spread)
        if low > high:
            return False, None
        rows.append((z, a, l, b, h, mean, error, guard))
    left = max(y-e-b+g for _, _, _, b, _, y, e, g in rows)
    right = min(y+e-a-g for _, a, _, _, _, y, e, g in rows)
    if left >= right:
        return True, None
    dc = (left+right)/2
    shifts, residuals = [], []
    for z, a, l, b, h, y, e, guard in rows:
        target = min(b, max(a, y-dc))
        for _ in range(56):
            mid = (l+h)/2
            if (z*cmath.exp(1j*mid)).real < target:
                l = mid
            else:
                h = mid
        phase = (l+h)/2
        residual = dc+(z*cmath.exp(1j*phase)).real-y
        if abs(residual)+guard/2 >= e:
            return True, None
        shifts.append(phase/omega)
        residuals.append(residual)
    return True, dict(dc_K=dc, shifts_s=shifts, residuals_K=residuals)


def infer(*, frequency_Hz, channels, real, imag, budget):
    """Search a common complex multiplier box with separate unknown DCs.

    Each frame is [start_s,end_s,mean_K,error_K,shift_s]. Use known
    durations, independent bounded shifts and exp(+i omega t).
    """
    f = float(frequency_Hz)
    x, X = map(float, real)
    y, Y = map(float, imag)
    if (not all(map(isfinite, (f, x, X, y, Y))) or f <= 0 or x > X or y > Y
            or not channels or type(budget) is not int or budget < 1):
        raise ValueError("expected positive frequency, ordered box, data and positive budget")
    data = [_prepare(f, channel) for channel in channels]
    queue = deque([(x, X, y, Y)])
    count = 0
    terminal = 0
    while queue and count < budget:
        x, X, y, Y = queue.popleft()
        count += 1
        a, b = x/2+X/2, y/2+Y/2
        c = complex(a, b)
        r = hypot(max(a-x, X-a), max(b-y, Y-b))
        results = [_check(rows, c, r, 2*pi*f) for rows in data]
        if not all(ok for ok, _ in results):
            continue
        if all(w is not None for _, w in results):
            return dict(status="witnessed", multiplier=[a, b], boxes=count,
                        channels=[w for _, w in results])
        if x < a < X and (X-x >= Y-y or not y < b < Y):
            queue.extend([(x, a, y, Y), (a, X, y, Y)])
        elif y < b < Y:
            queue.extend([(x, X, y, b), (x, X, b, Y)])
        else:
            terminal += 1
    pending = terminal+len(queue)
    return dict(status="unresolved" if pending else "incompatible", boxes=count, pending=pending)
