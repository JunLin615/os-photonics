"""Nonnegative pilot exposures for a signed transmitted power margin."""
from fractions import Fraction
import json
import math
import sys
from .pupil_film import _prepare
from .pupil_shift import _area, _variation
from .sector_pupil import _interval, _monitor, _number


def _outward(value, sign):
    return math.nextafter(float(value), sign*math.inf)


def _extreme(values, constraints, sign):
    # Every nonzero duty belongs to one exposure only. A group's
    # weighted-open-area constraint is a continuous knapsack.
    free = set(range(len(values)))
    result = 0
    for capacities, lo, hi in constraints:
        order = [i for i, w in enumerate(capacities) if w]
        order.sort(key=lambda i: sign*values[i]/capacities[i], reverse=True)
        used = 0
        for i in order:
            free.remove(i)
            target = hi if sign*values[i] >= 0 else lo
            amount = min(capacities[i], max(0, target-used))
            used += amount
            result += values[i]*amount/capacities[i]
    return result + sum(values[i] for i in free if sign*values[i] > 0)


class Monitor:
    """Design one or two spatial duty patterns before any survival reading."""

    def __init__(self, *, source, target_nm, pilot_nm, stack, target, limit,
                 tiles=(1, 1), angle_panels=16, levels=255):
        if not isinstance(source, str) or not source.strip():
            raise ValueError("declare a source for the pupil and film")
        if min(_number(target_nm), _number(pilot_nm)) <= 0:
            raise ValueError("positive vacuum wavelengths required")
        if type(levels) is not int or levels < 1 or not 0 <= _number(limit) <= 1:
            raise ValueError("expected positive integer peak code and a fractional limit")
        cells, watts, pair = self._optics(stack, target, target_nm, tiles, angle_panels)
        if min(watts) <= 0:
            raise ValueError("expected positive target powers")
        self._metadata = dict(source=source, target_nm=target_nm, pilot_nm=pilot_nm,
                              limit=limit, levels=levels, tiles=tuple(tiles), angle_panels=angle_panels)
        self._cells = cells
        self._areas = list(map(_area, cells))
        self._values = [[w*(t-_number(limit)) for w, t in zip(watts, side)] for side in pair]
        midpoint = [(a+b)/(2*s) for a, b, s in zip(*self._values, self._areas)]
        self._codes = {}
        for name, sign in (("positive", 1), ("negative", -1)):
            part = [max(Fraction(0), sign*g) for g in midpoint]
            peak = max(part)
            if peak:
                self._codes[name] = tuple(round(levels*p/peak) for p in part)

    def _optics(self, stack, target, target_nm, tiles, angle_panels):
        return _prepare(stack, target, target_nm, tiles, angle_panels)[:3]

    def recipe(self):
        """Duty codes in target order, v then u, u changing fastest."""
        return dict(self._metadata, codes=dict(self._codes),
                    rectangles=[list(map(float, rect)) for rect in self._cells])

    def assess(self, *, readings, calibration_source, chromatic_error, weight_error, shift_u, shift_v):
        """Enclose transmitted minus limit times surviving power in watts."""
        report, args = self._constraints(readings, calibration_source, chromatic_error,
                                         weight_error, shift_u, shift_v)
        if args is None:
            return report
        return dict(report, **self._estimate(self._values, *args))

    def _constraints(self, readings, calibration_source, chromatic_error, weight_error, shift_u, shift_v):
        if not isinstance(calibration_source, str) or not calibration_source.strip():
            raise ValueError("declare calibration and registration assumptions")
        if not isinstance(readings, dict) or readings.keys() != self._codes.keys():
            raise ValueError("supply exactly the active pattern readings")
        delta, eta = _number(chromatic_error), _number(weight_error)
        if not 0 <= delta <= 1 or not 0 <= eta < 1:
            raise ValueError("expected mean error in [0,1] and illumination error in [0,1)")
        rx, ry = [max(map(abs, _interval(pair))) for pair in (shift_u, shift_v)]
        if max(rx, ry) > 2:
            raise ValueError("shifts must be in [-2,2]")
        diagnostics = {}
        report = dict(self._metadata, calibration_source=calibration_source, diagnostics=diagnostics,
                      chromatic_error=chromatic_error, weight_error=weight_error,
                      shift_u=shift_u, shift_v=shift_v)
        constraints = []
        for name, codes in self._codes.items():
            interval = _monitor(readings[name], 0)
            if interval is None:
                return dict(report, status="incompatible", pattern=name), None
            duty = [Fraction(n, self._metadata["levels"]) for n in codes]
            capacities = [s*d for s, d in zip(self._areas, duty)]
            area = sum(capacities)
            # Normalization uses the actual unmasked pattern. Switching
            # to nominal weights costs at most the larger of the total
            # possible added and removed illumination divided by area.
            added = sum(s*min(eta, 1-d) for s, d in zip(self._areas, duty))
            removed = sum(s*min(eta, d) for s, d in zip(self._areas, duty))
            drift = max(added, removed)/area
            lo, hi = max(0, interval[0]-drift-delta), min(1, interval[1]+drift+delta)
            constraints.append((capacities, area*lo, area*hi))
            diagnostics[name] = dict(weight_allowance=_outward(drift, 1),
                                     mean=[max(0., _outward(lo, -1)), min(1., _outward(hi, 1))])
        return report, (constraints, rx, ry)

    def _estimate(self, envelopes, constraints, rx, ry, *, allocate=False):
        endpoints, allowances = [], []
        for sign, values in zip((-1, 1), envelopes):
            density = [v/s for v, s in zip(values, self._areas)]
            error = _variation(self._cells, density, rx, ry)
            value = _extreme(values, constraints, sign)
            # Passive mask, even if registration is completely lost.
            physical = sum(v for v in values if sign*v > 0)
            endpoints.append(_outward(sign*min(sign*physical, sign*value+error), sign))
            allowances.append(_outward(error, 1))
        status = "below" if endpoints[1] < 0 else "above" if endpoints[0] > 0 else "unresolved"
        report = dict(status=status, residual_W=endpoints, registration_allowance_W=allowances)
        if allocate:
            report["extra_shift"] = dict(u=0., v=0., equal=0.)
            if status != "unresolved":
                # A strict sign must come from the translated residual
                # bound. The passive cap alone always includes zero.
                i = 1 if status == "below" else 0
                slack = Fraction(abs(endpoints[i]))
                density = [v/s for v, s in zip(envelopes[i], self._areas)]
                du = _variation(self._cells, density, 1, 0)
                dv = _variation(self._cells, density, 0, 1)
                for name, rate, cap in (("u", du, 2-rx), ("v", dv, 2-ry),
                                        ("equal", du+dv, 2-max(rx, ry))):
                    limit = min(cap, slack/rate) if rate else cap
                    report["extra_shift"][name] = max(0., _outward(limit, -1))
        return report


if __name__ == "__main__":
    request = json.load(sys.stdin)
    monitor = Monitor(**request["design"])
    output = dict(recipe=monitor.recipe())
    if "assessment" in request:
        output["assessment"] = monitor.assess(**request["assessment"])
    print(json.dumps(output, allow_nan=False))
