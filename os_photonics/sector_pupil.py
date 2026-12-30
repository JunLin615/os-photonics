"""Calibrated sector monitor and continuous relative pupil rotation."""
from fractions import Fraction
import json
import math
import sys


def _number(value):
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError("expected a finite number")
    return Fraction(str(value))


def _interval(values):
    if not isinstance(values, (list, tuple)) or len(values) != 2:
        raise ValueError("expected [lower, upper]")
    lo, hi = map(_number, values)
    if lo > hi:
        raise ValueError("reversed interval")
    return lo, hi


def _sectors(rows):
    if not isinstance(rows, list) or not rows:
        raise ValueError("expected an azimuthal partition")
    start = 0
    for row in rows:
        end = _number(row["end_deg"])
        if not start < end <= 360:
            raise ValueError("sector edges must increase from zero to 360")
        yield start, end, row
        start = end
    if start != 360:
        raise ValueError("incomplete pupil ring")


def _monitor(row, chromatic):
    # Normalized reading = gain * pilot keep + offset.
    y0, y1 = _interval(row["reading"])
    g0, g1 = _interval(row["gain"])
    b0, b1 = _interval(row["offset"])
    if g0 <= 0:
        raise ValueError("gain must be positive")
    lo = max(0, (y0-b1)/g1)
    hi = min(1, (y1-b0)/g0)
    if lo > hi:
        return None
    return max(0, lo-chromatic), min(1, hi+chromatic)


def _powers(rings, rotation):
    # Each monitor cell has just one mask weight, even across a 360° seam.
    for targets, monitors in rings:
        for start, end in monitors:
            a = (start + rotation) % 360
            b = a + (end-start)
            incident = transmitted = 0
            for left, right, density, response in targets:
                span = max(0, min(right, b)-max(left, a))
                span += max(0, min(right, b-360)-left)
                incident += span*density
                transmitted += span*density*response
            yield incident, transmitted


def _endpoint(powers, limits, high):
    # At optimum increase the weight at local T above the current
    # ratio for maximization (below it for minimization).
    order = sorted(range(len(powers)), key=lambda i: powers[i][1]/powers[i][0],
                   reverse=high)
    keep = [lo for lo, _ in limits]
    w = sum(m*p for m, (p, _) in zip(keep, powers))
    t = sum(m*q for m, (_, q) in zip(keep, powers))
    for i in order:
        p, q = powers[i]
        if w and (q*w <= t*p if high else q*w >= t*p):
            break
        step = limits[i][1]-keep[i]
        w += step*p
        t += step*q
        keep[i] += step
    return t/w, w, keep


def bounds(*, source, target_nm, pilot_nm, rings, rotation_deg, chromatic_error):
    """Bound transmitted / surviving target power in a discrete angular pupil.

    Each ring has angle_deg, target and pilot. Each sector ends at end_deg.
    Rotate the pilot pattern toward increasing target azimuth by rotation_deg.
    """
    if not isinstance(source, str) or not source.strip():
        raise ValueError("declare model and calibration provenance")
    if min(_number(target_nm), _number(pilot_nm)) <= 0:
        raise ValueError("positive vacuum wavelengths required")
    if not isinstance(rings, list) or not rings:
        raise ValueError("expected illuminated rings")
    start, end = _interval(rotation_deg)
    chromatic = _number(chromatic_error)
    if not -360 <= start <= end <= 360 or not 0 <= chromatic <= 1:
        raise ValueError("expected rotation within ±360° and error in [0,1]")
    events = {start, end}
    angles = set()
    tables, limits = [], []
    total = 0
    for ring in rings:
        angle = _number(ring["angle_deg"])
        if angle in angles or not 0 < angle <= 90:
            raise ValueError("use distinct polar angles in (0,90]")
        angles.add(angle)
        targets, monitors = [], []
        for a, b, row in _sectors(ring["target"]):
            w = _number(row["incident_W"])
            transmission = _number(row["T"])
            if w <= 0 or not 0 <= transmission <= 1:
                raise ValueError("require positive input watts and passive transmission")
            targets.append((a, b, w/(b-a), transmission))
            total += w
        for a, b, row in _sectors(ring["pilot"]):
            limits.append(_monitor(row, chromatic))
            monitors.append((a, b))
            for left, *_ in targets:
                for turn in (-360, 0, 360):
                    alignment = left-a+turn
                    if start < alignment < end:
                        events.add(alignment)
        tables.append((targets, monitors))

    report = dict(source=source, target_nm=target_nm, pilot_nm=pilot_nm,
                  rotation_deg=rotation_deg, chromatic_error=chromatic_error)
    if None in limits:
        return dict(report, status="incompatible", pilot_index=limits.index(None))
    report["keep_intervals"] = [[float(a), float(b)] for a, b in limits]
    if all(hi == 0 for _, hi in limits):
        return dict(report, status="dark")
    extrema = [None, None]
    for rotation in sorted(events):
        powers = list(_powers(tables, rotation))
        for high in (False, True):
            ratio, w, keep = _endpoint(powers, limits, high)
            old = extrema[high]
            if old is None or (ratio > old[0] if high else ratio < old[0]):
                extrema[high] = (ratio, dict(fraction=float(ratio), retained=float(w/total),
                                             rotation_deg=float(rotation), keep=list(map(float, keep))))
    low, high = extrema
    return dict(report, status="bounded", dark_possible=all(lo == 0 for lo, _ in limits),
                orientations=len(events), low=low[1], high=high[1],
                fraction=[math.nextafter(float(low[0]), 0.), math.nextafter(float(high[0]), 1.)])


if __name__ == "__main__":
    print(json.dumps(bounds(**json.load(sys.stdin)), allow_nan=False))
