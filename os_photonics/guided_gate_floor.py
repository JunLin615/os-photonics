"""Convert calibrated gate means into conditional lower bounds on incident power."""
from .film_loads import _finite, _vector
from .guided_plateau import plateau


def _distance(offset, width):
    """Mean absolute distance from a point to a uniform gate."""
    return offset if 2*offset >= width else width/4+offset**2/width


def _readings(readings, gain, offset_W, slew_W_s, rounds, step_s):
    from fractions import Fraction
    if (not _vector(gain, 2) or not 0 < gain[0] <= gain[1] or not _vector(offset_W, 2)
            or offset_W[0] > offset_W[1] or not _finite(slew_W_s) or slew_W_s < 0
            or type(rounds) is not int or rounds < 1 or not _finite(step_s) or step_s <= 0
            or not isinstance(readings, (list, tuple)) or not readings):
        raise ValueError("check gain, offset, slew, grid and readings")
    rows = []
    for row in readings:
        if not _vector(row, 5) or row[1] <= 0 or min(row[2], row[4]) < 0:
            raise ValueError("need [center_s, width_s, jitter_s, reading_W, error_W]")
        rows.append(tuple(map(Fraction, row)))
    return rows


def gate_floor(*, readings, gain, offset_W, slew_W_s, rounds, step_s, **model):
    """All timestamps relative to the analysis start. No data compatibility guarantee."""
    from fractions import Fraction
    from math import nextafter
    rows = _readings(readings, gain, offset_W, slew_W_s, rounds, step_s)
    report = dict(status="inconsistent", compatibility="rejected", limit_s=None)
    g = Fraction(gain[1])
    lower_offset, upper_offset = map(Fraction, offset_W)
    slew, step = Fraction(slew_W_s), Fraction(step_s)
    for i, (x, w, j, y, e) in enumerate(rows):
        if y+e < lower_offset:
            return dict(report, conflict=[i])
        for k, (a, b, c, d, f) in enumerate(rows[:i]):
            # Couple the same quantiles of both gates. The common offset cancels.
            separation = abs(x-a)+j+c+abs(w-b)/4
            if abs(y-d) > e+f+g*slew*separation:
                return dict(report, conflict=[k, i])
    floors = []
    for i in range(rounds):
        best = Fraction(0)
        for x, w, j, y, e in rows:
            far = max(abs(i*step-x), abs((i+1)*step-x))+j
            best = max(best, (y-e-upper_offset)/g-slew*_distance(far, w))
        value = float(best)
        floors.append(nextafter(value, 0.) if value > best else value)
    suffix = floors.copy()
    for i in range(rounds-2, -1, -1):
        suffix[i] = min(suffix[i], suffix[i+1])
    first = next((i for i, p in enumerate(suffix) if p > 0), rounds)
    report.update(status="unresolved", compatibility="necessary_checks_only", lower_W=floors,
                  suffix_W=suffix, skipped_steps=first)
    if first == rounds:
        return report
    result = plateau(**model, floor_W=suffix[first:], step_s=step_s, rounds=rounds-first)
    report.update(status=result["status"], plateau=result)
    if result["status"] == "exit":
        report["limit_s"] = first*step_s+result["limit_s"]
    return report
