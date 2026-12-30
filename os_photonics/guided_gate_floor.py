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


def pair_conflict(rows, gain_slew):
    """Necessary mean-distance test for arbitrary Lipschitz histories."""
    for i, (x, w, j, y, e) in enumerate(rows):
        for k, (a, b, c, d, f) in enumerate(rows[:i]):
            # Couple equal quantiles. Mean absolute distance increases
            # with center separation and covers unequal widths exactly.
            separation = _distance(abs(x-a)+j+c, abs(w-b))
            if abs(y-d) > e+f+gain_slew*separation:
                return [k, i]
    return None


def gate_bounds(*, readings, gain, offset_W, slew_W_s, rounds, step_s, subdivisions=1, signed=False):
    """All timestamps relative to the analysis start. No data compatibility guarantee."""
    from fractions import Fraction
    from math import nextafter
    rows = _readings(readings, gain, offset_W, slew_W_s, rounds, step_s)
    if type(subdivisions) is not int or subdivisions < 1:
        raise ValueError("need positive integer subdivisions")
    report = dict(status="inconsistent", compatibility="rejected", limit_s=None)
    g = Fraction(gain[1])
    lower_offset, upper_offset = map(Fraction, offset_W)
    slew, step = Fraction(slew_W_s), Fraction(step_s)
    for i, (x, w, j, y, e) in enumerate(rows):
        if y+e < lower_offset:
            return dict(report, conflict=[i])
    conflict = pair_conflict(rows, g*slew)
    if conflict is not None:
        return dict(report, conflict=conflict)
    means = [(x, w, j, (y-e-upper_offset)/g) for x, w, j, y, e in rows]
    if type(signed) is not bool and signed not in ("continuous", "corners", "joint", "ordered"):
        raise ValueError("use boolean signed, continuous, corners, joint or ordered")
    pairs, curves, robust, joint = [], [], [], []
    if signed:
        from .guided_gate_signed import candidates, signed_cost
        pairs = list(candidates(rows, g, upper_offset, slew))
        report["pair_candidates"] = len(pairs)
        if signed in ("continuous", "corners", "joint", "ordered"):
            from .guided_gate_signed import envelopes, optimal
            curves = list(envelopes(rows, g, upper_offset, slew))
            report["envelopes"] = len(curves)
        if signed in ("corners", "joint", "ordered"):
            from .guided_gate_signed import robust_pairs
            robust = list(robust_pairs(rows, g, upper_offset, slew))
            report["corner_candidates"] = len(robust)
        if signed in ("joint", "ordered"):
            from .guided_gate_signed import joint_pairs, joint_floor
            joint = list(joint_pairs(rows, g, upper_offset, slew))
            report["joint_candidates"] = len(joint)
            if signed == "ordered":
                extra = list(joint_pairs(rows, g, upper_offset, slew, ordered_only=True))
                report["ordered_candidates"] = len(extra)
                joint.extend(extra)
    width = step/subdivisions

    def piece(i):
        a, b = i*width, (i+1)*width
        best = Fraction(0)
        for x, w, j, mean in means:
            far = max(abs(a-x), abs(b-x))+j
            best = max(best, mean-slew*_distance(far, w))
        for positive, negative, weight, floor in pairs:
            if floor > best:
                best = max(best, floor-slew*signed_cost(positive, negative, (a, b), weight))
        for curve in curves:
            # The exact optimized floor is concave in time.
            if curve[-1]+slew*curve[1] > best:
                best = max(best, min(optimal(a, *curve, slew), optimal(b, *curve, slew)))
        for ends, away, weight, floor in robust:
            if floor > best:
                for end in ends:
                    # A unit ramp gives a cheap necessary cost.
                    center = (1+weight)*end[0]-weight*away[0]
                    if floor-slew*max(abs(a-center), abs(b-center)) <= best:
                        break
                else:
                    cost = max(signed_cost(end, away, (a, b), weight) for end in ends)
                    best = max(best, floor-slew*cost)
        for curve in joint:
            if curve[-1]+slew*curve[2] > best:
                best = max(best, min(joint_floor(a, *curve, slew), joint_floor(b, *curve, slew)))
        return best

    floors = []
    for i in range(rounds):
        # Each subinterval may use a different gate, but the thermal
        # step needs one bound valid over all subintervals.
        best = min(piece(i*subdivisions+j) for j in range(subdivisions))
        value = float(best)
        floors.append(nextafter(value, 0.) if value > best else value)
    suffix = floors.copy()
    for i in range(rounds-2, -1, -1):
        suffix[i] = min(suffix[i], suffix[i+1])
    first = next((i for i, p in enumerate(suffix) if p > 0), rounds)
    report.update(status="unresolved", compatibility="necessary_checks_only", lower_W=floors,
                  suffix_W=suffix, skipped_steps=first)
    return report


def gate_floor(*, readings, gain, offset_W, slew_W_s, rounds, step_s, subdivisions=1, **model):
    """Check an arbitrary supported material using floating-point thermal comparisons."""
    report = gate_bounds(readings=readings, gain=gain, offset_W=offset_W, slew_W_s=slew_W_s,
                         rounds=rounds, step_s=step_s, subdivisions=subdivisions)
    if report["status"] == "inconsistent":
        return report
    first, suffix = report["skipped_steps"], report["suffix_W"]
    if first == rounds:
        return report
    result = plateau(**model, floor_W=suffix[first:], step_s=step_s, rounds=rounds-first)
    report.update(status=result["status"], plateau=result)
    if result["status"] == "exit":
        report["limit_s"] = first*step_s+result["limit_s"]
    return report
