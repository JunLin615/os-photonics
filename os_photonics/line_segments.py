"""Average two-model force bounds over time-tagged phase acquisitions."""
from fractions import Fraction
import json
import sys


def weight_box(values, bounds):
    """Range of a weighted sum with coordinate bounds and sum of weights one."""
    from flint import arb
    if not values or len(values) != len(bounds) or any(len(b) != 2 for b in bounds):
        raise ValueError("require one normalized weight range per gate")
    if any(type(x) not in (int, str) for b in bounds for x in b):
        raise ValueError("use integer or rational-string weight endpoints")
    limits = [tuple(map(Fraction, b)) for b in bounds]
    if any(not 0 <= lo <= hi <= 1 for lo, hi in limits):
        raise ValueError("require ordered normalized weights")
    rest = 1-sum(lo for lo, hi in limits)
    if rest < 0 or sum(hi for lo, hi in limits) < 1:
        raise ValueError("no normalized weight vector")

    def endpoint(upper):
        # Directed binary endpoints are exact dyadic values. Fill from
        # the lower allocation in order of marginal value.
        coeff = [Fraction(str((v.upper() if upper else v.lower()).fmpq())) for v in values]
        remaining, total = rest, Fraction(0)
        for c, (lo, hi) in sorted(zip(coeff, limits), reverse=upper):
            extra = min(hi-lo, remaining)
            total += c*(lo+extra)
            remaining -= extra
        return arb(str(total))

    return endpoint(False).union(endpoint(True))


def _reduce(*, marginals, basis, source, kind, power, phases, weights, alpha, floor_N,
           constant_power_ratio, matched_force_weights, bits=224, unit_projection=False, weight_ranges=None,
           boundary_ranges_s=None, nominal_window_s=None):
    """One power monitor and common positive relative weights across lines."""
    from flint import arb, ctx
    from .line_force import replay as gate
    from .line_readback import render_force
    from .line_timing import boundaries, time_box
    from .radial_enclosure import _real
    expect_constant = not marginals
    if (not phases or len(weights) != len(phases) or constant_power_ratio is not expect_constant
            or matched_force_weights is not True or type(alpha) not in (float, int)
            or not len(phases)*1e-12 <= alpha < 1 or type(bits) is not int or not 96 <= bits <= 512):
        raise ValueError("require matching power model, gate weights and adequate risk")
    with ctx.workprec(bits):
        w = list(map(_real, weights))
        if not all(x > 0 for x in w):
            raise ValueError("require positive relative weights")
        total = sum(w)
        variable = nominal_window_s is not None
        if variable and boundary_ranges_s is None:
            raise ValueError("nominal window requires boundary limits")
        if boundary_ranges_s is not None:
            if weight_ranges is not None:
                raise ValueError("choose time boundaries or weight ranges")
            bounds = boundaries(boundary_ranges_s, len(w), variable)
            start, stop = bounds[0][0], bounds[-1][0]
            if variable:
                if (not isinstance(nominal_window_s, (list, tuple)) or len(nominal_window_s) != 2
                        or any(type(t) not in (int, str) for t in nominal_window_s)):
                    raise ValueError("require two nominal window endpoints in seconds")
                start, stop = map(Fraction, nominal_window_s)
                if not bounds[0][0] <= start <= bounds[0][1] or stop <= start:
                    raise ValueError("require a feasible positive nominal window")
            exact = list(map(Fraction, weights))
            cumulative = Fraction(0)
            for x, (lo, hi) in zip(exact, bounds[1:]):
                cumulative += x
                if not lo <= start+(stop-start)*cumulative/sum(exact) <= hi:
                    raise ValueError("nominal boundary outside range")
        if weight_ranges is not None:
            weight_box([arb(0)]*len(w), weight_ranges)
            exact = list(map(Fraction, weights))
            if not all(Fraction(lo) <= x/sum(exact) <= Fraction(hi)
                       for x, (lo, hi) in zip(exact, weight_ranges)):
                raise ValueError("nominal weight outside range")
        floor = _real(floor_N)
        results = [gate(basis=basis, source=source, kind=kind, power=power, phase=phase,
                        alpha=alpha/len(phases), floor_N=floor_N, bits=bits,
                        unit_projection=unit_projection) for phase in phases]
        report = dict(source=source, kind=kind, alpha=alpha)
        if not marginals:
            report["gates"] = results
        if any(r["status"] == "incompatible" for r in results):
            return dict(report, status="incompatible")
        if any("force_N" not in r for r in results):
            return dict(report, status="unresolved")

        def combine(field):
            if boundary_ranges_s is not None:
                return [time_box(list(map(arb, row)), boundary_ranges_s, variable)
                        for row in zip(*(r[field] for r in results))]
            if weight_ranges is not None:
                return [weight_box(list(map(arb, row)), weight_ranges)
                        for row in zip(*(r[field] for r in results))]
            return [sum(x*arb(y) for x, y in zip(w, row))/total
                    for row in zip(*(r[field] for r in results))]

        if marginals:
            return dict(report, status="bounded", power_ratio=results[0]["power_ratio"],
                        imaginary=[v.str(more=True) for v in combine("imaginary")])
        force = combine("force_N")
        formatted, signs = render_force(force, floor)
        status = "unresolved" if 0 in signs else "same" if signs[0] == signs[1] else "opposite"
        return dict(report, status=status, signs=signs, force_N=formatted,
                    imaginary=[v.str(more=True) for v in combine("imaginary")])


def replay(*, basis, source, kind, power, phases, weights, alpha, floor_N,
           constant_power_ratio, matched_force_weights, bits=224, unit_projection=False, weight_ranges=None,
           boundary_ranges_s=None, nominal_window_s=None):
    """One power monitor and common positive relative weights across lines."""
    return _reduce(marginals=False, **locals())


def solve(*, setup, frame):
    try:
        from .line_force import prepare
    except ModuleNotFoundError as exc:
        if exc.name != "flint":
            raise
        return dict(status="missing_dependency", package="python-flint")
    return replay(basis=prepare(**setup), bits=setup.get("bits", 224), **frame)


if __name__ == "__main__":
    json.dump(solve(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
