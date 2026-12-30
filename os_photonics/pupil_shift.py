"""Pupil monitor averages with subpixel ambiguity and chromatic translation."""
from fractions import Fraction
import json
import math
import sys
from .sector_pupil import _number, _interval, _monitor


def _rectangle(row):
    a, b = _interval(row["u"])
    c, d = _interval(row["v"])
    if a == b or c == d or max(a*a, b*b)+max(c*c, d*d) > 1:
        raise ValueError("require nonempty rectangles in the unit disk")
    return a, b, c, d


def _area(rect):
    a, b, c, d = rect
    return (b-a)*(d-c)


def _overlap(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return max(0, min(b, f)-max(a, e))*max(0, min(d, h)-max(c, g))


def _cells(rows):
    if not isinstance(rows, list) or not rows:
        raise ValueError("expected a list of pupil cells")
    cells = [_rectangle(row) for row in rows]
    for i, cell in enumerate(cells):
        if any(_overlap(cell, other) for other in cells[:i]):
            raise ValueError("cells in one image may not overlap")
    return cells


def _groups(targets, pilots, limits, x, y):
    # Each group's constraint is on a total open area. Target index
    # -1 denotes area outside the illuminated target.
    free = list(map(_area, targets))
    for (a, b, c, d), (lo, hi) in zip(pilots, limits):
        rect = a+x, b+x, c+y, d+y
        area = _area(rect)
        rest = area
        pieces = []
        for i, target in enumerate(targets):
            overlap = _overlap(target, rect)
            if overlap:
                free[i] -= overlap
                rest -= overlap
                pieces.append((i, overlap))
        if rest:
            pieces.append((-1, rest))
        yield lo*area, hi*area, pieces
    for i, area in enumerate(free):
        if area:
            yield 0, area, [(i, area)]


def _fill(groups, score, density, total=None):
    # Maximize a linear functional. Prefer illuminated pieces at ties
    # so a dark pupil cannot hide an equally optimal bright witness.
    weight = [0]*len(density)
    witness = []
    if total is not None:
        # The first group is a measured subset of the full monitor.
        # Its best mandatory area is fixed. Merge the remaining allowed
        # part with its complement and enforce the total open area.
        lo, hi, pieces = groups[0]
        used = 0
        allocation, optional = {}, []
        for i, area in sorted(pieces, key=lambda p: (score[p[0]], density[p[0]]), reverse=True):
            mandatory = min(area, max(0, lo-used))
            cap = min(area, max(0, hi-used))
            allocation[0, i] = mandatory
            optional.append((0, i, cap-mandatory))
            used += area
        optional.extend((1, i, area) for i, area in groups[1][2])
        used = lo
        for j, i, area in sorted(optional, key=lambda p: (score[p[1]], density[p[1]]), reverse=True):
            amount = min(area, max(0, (total[1] if score[i] >= 0 else total[0])-used))
            allocation[j, i] = allocation.get((j, i), 0)+amount
            used += amount
        for j, (_, _, pieces) in enumerate(groups[:2]):
            shares = []
            for i, area in pieces:
                amount = allocation[j, i]
                weight[i] += amount*density[i]
                shares.append((i, float(amount/area)))
            witness.append(shares)
        groups = groups[2:]
    for lo, hi, pieces in groups:
        used = 0
        shares = []
        for i, area in sorted(pieces, key=lambda p: (score[p[0]], density[p[0]]), reverse=True):
            amount = min(area, max(0, (hi if score[i] >= 0 else lo)-used))
            used += amount
            weight[i] += amount*density[i]
            shares.append((i, float(amount/area)))
        witness.append(shares)
    return sum(weight), weight, witness


def _endpoint(groups, density, response, sign, total=None):
    # Start on the feasible side of the fractional optimum. The ratio
    # improves strictly until the residual is zero, with finite vertices.
    ratio = min(response[:-1]) if sign > 0 else max(response[:-1])
    while True:
        score = [sign*p*(t-ratio) for p, t in zip(density, response)]
        power, weight, witness = _fill(groups, score, density, total)
        if not power:
            return None
        value = sum(w*t for w, t in zip(weight, response))/power
        if value == ratio:
            return value, power, witness, weight
        ratio = value


def _variation(cells, values, rx, ry):
    # Translation of a signed density preserves its integral. A [0,1]
    # mask can pick up at most half the L1 difference. Integrate the
    # absolute jump after combining all incident edges on each line.
    total = Fraction(0)
    for start, side, radius in ((0, 2, rx), (2, 0, ry)):
        if not radius:
            continue
        lines = {}
        for rect, value in zip(cells, values):
            a, b = rect[side:side+2]
            for position, jump in ((rect[start], value), (rect[start+1], -value)):
                events = lines.setdefault(position, {})
                events[a] = events.get(a, 0)+jump
                events[b] = events.get(b, 0)-jump
        for events in lines.values():
            previous = jump = 0
            for point, change in sorted(events.items()):
                total += radius*(point-previous)*abs(jump)
                jump += change
                previous = point
    return total/2


def _samples(pair, count):
    a, b = _interval(pair)
    if not -2 <= a <= b <= 2:
        raise ValueError("shifts must be in [-2,2]")
    if a == b:
        return [a], 0
    step = (b-a)/count
    return [a+i*step for i in range(count+1)], step/2


def bounds(*, source, target_nm, pilot_nm, target, pilot, shift_u, shift_v,
           chromatic_error, panels=4, combine_edges=False):
    """Bound target transmitted / surviving watts for pixel-averaged pilot data."""
    return _solve(targets=_cells(target), watts=[_number(row["incident_W"]) for row in target],
                  trans=[_number(row["T"]) for row in target], source=source, target_nm=target_nm,
                  pilot_nm=pilot_nm, pilot=pilot, shift_u=shift_u, shift_v=shift_v,
                  chromatic_error=chromatic_error, panels=panels, combine_edges=combine_edges)


def _solve(*, targets, watts, trans, source, target_nm, pilot_nm, pilot, shift_u, shift_v,
           chromatic_error, panels, response_bounds=None, total=None, combine_edges=False):
    if not isinstance(source, str) or not source.strip():
        raise ValueError("declare model and calibration provenance")
    if min(_number(target_nm), _number(pilot_nm)) <= 0:
        raise ValueError("positive vacuum wavelengths required")
    if type(panels) is not int or panels <= 0:
        raise ValueError("expected a positive integer panel count")
    delta = _number(chromatic_error)
    if not 0 <= delta <= 1:
        raise ValueError("expected absolute keep error in [0,1]")
    xs, rx = _samples(shift_u, panels)
    ys, ry = _samples(shift_v, panels)
    pilots = _cells(pilot)
    if min(watts) <= 0 or min(trans) < 0 or max(trans) > 1:
        raise ValueError("expected positive watts and passive transmission")
    density = [w/_area(cell) for w, cell in zip(watts, targets)] + [0]
    limits = [_monitor(row, delta) for row in pilot]
    report = dict(source=source, target_nm=target_nm, pilot_nm=pilot_nm,
                  shift_u=shift_u, shift_v=shift_v, chromatic_error=chromatic_error,
                  panels=panels)
    if None in limits:
        return dict(report, status="incompatible", pilot_index=limits.index(None))
    if total is not None:
        # Project the joint pilot constraints onto the total and subset
        # before expanding for wavelength mismatch. Both are area units.
        whole = _monitor(total, 0)
        if whole is None:
            return dict(report, status="incompatible")
        a, b = map(_area, pilots)
        lo, hi = [v*(a+b) for v in whole]
        left, right = [v*a for v in _monitor(pilot[0], 0)]
        if left > hi or lo > right+b:
            return dict(report, status="incompatible")
        limits[0] = max(0, max(left, lo-b)/a-delta), min(1, min(right, hi)/a+delta)
        total = max(0, max(lo, left)-delta*(a+b)), min(a+b, min(hi, right+b)+delta*(a+b))
    # Translating a rectangle can replace at most this many incident
    # watts, even for a discontinuous mask taking values in [0,1].
    errors = [w-p*max(0, b-a-rx)*max(0, d-c-ry)
              for w, p, (a, b, c, d) in zip(watts, density, targets)]
    if type(combine_edges) is not bool:
        raise ValueError("expected a boolean combine_edges")
    power_error = sum(errors)
    if combine_edges:
        report["combine_edges"] = True
        power_error = min(power_error, _variation(targets, density, rx, ry))
    extrema, outer = {}, {}
    dark = False
    for x in xs:
        for y in ys:
            groups = list(_groups(targets, pilots, limits, x, y))
            minimum = _fill(groups, [-p for p in density], density, total)[0]-power_error
            dark |= minimum <= 0
            for sign, name in ((-1, "low"), (1, "high")):
                result = _endpoint(groups, density, trans+[0], sign, total)
                bound = max(sign*t for t in trans)
                if result:
                    value, power, witness, weight = result
                    if minimum > 0 or not any(errors):
                        residual = sum(e*abs(t-value) for e, t in zip(errors, trans))
                        if combine_edges:
                            scores = [p*(t-value) for p, t in zip(density, trans)]
                            residual = min(residual, _variation(targets, scores, rx, ry))
                        bound = min(bound, sign*value+(residual/minimum if residual else 0))
                    if name not in extrema or sign*value > extrema[name][0]:
                        point = dict(fraction=float(value), retained=float(power/sum(watts)),
                                     shift=[float(x), float(y)], keep=witness)
                        if response_bounds is not None:
                            # Replay this same feasible mask against both film envelopes.
                            point.pop("fraction")
                            point["fraction_range"] = [
                                math.nextafter(float(sum(w*t for w, t in zip(weight, row))/power), side)
                                for side, row in enumerate(response_bounds)]
                        extrema[name] = sign*value, point
                elif not any(errors):
                    continue
                outer[name] = max(outer.get(name, -1), bound)
    if not extrema:
        return dict(report, status="unresolved" if any(errors) else "dark")
    return dict(report, status="bounded", dark_not_excluded=dark,
                samples=len(xs)*len(ys), low=extrema["low"][1], high=extrema["high"][1],
                fraction=[math.nextafter(float(-outer["low"]), 0.),
                          math.nextafter(float(outer["high"]), 1.)])


if __name__ == "__main__":
    print(json.dumps(bounds(**json.load(sys.stdin)), allow_nan=False))
