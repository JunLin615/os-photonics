"""Unequal decay rates and a shared clock. #7 comment 8230525282."""
from fractions import Fraction as Q
import json

from flint import arb, ctx
from scipy.optimize import minimize_scalar
import os_physics
from os_physics.pulse_reference import scalar_pulse
from beam_pulse_check import events


def ball(x):
    x = Q(x)
    return arb(x.numerator)/x.denominator


def windows(a, e):
    """Quarter-second on-time in a half-second support, fixed first moment."""
    b, length = a+Q(1, 2), Q(1, 4)
    u = a+length*(length/2-e)/(length-e)
    v, w = u+length-e, b-e
    assert a <= u <= v <= w <= b
    pair = [(u, v), (w, b)], [(a, u), (v, w)]
    for spans in pair:
        assert sum(y-x for x, y in spans) == length
        assert 2*sum(y*y-x*x for x, y in spans) == a+length
    return pair


def study(j, q, k, c):
    a, b = Q(j, 2), Q(j+1, 2)
    rates = [ball(v)/ball(c) for v in k]

    def component(i, t):
        return ball(q[i])*((t-1)*rates[i]).exp()/ball(c)

    def g(t):
        return component(0, t)-component(1, t)

    def end(i, spans):
        return 4*sum(component(i, ball(y))-component(i, ball(x)) for x, y in spans)/rates[i]

    def value(e):
        spans = windows(a, e)[0]
        return end(0, spans)-end(1, spans)

    # Floating search proposes a rational witness. Only the verified
    # objective and affine bound below enter the reported gap.
    fit = minimize_scalar(lambda e: -float(value(Q(e))), bounds=(0, .125),
                          method="bounded", options=dict(xatol=1e-13))
    e = max([Q(), Q(1, 8), Q(fit.x)], key=lambda x: float(value(x)))
    high, low = windows(a, e)
    u, v = high[0]
    w = high[1][0]
    left, right = (v, w) if u == a else (u, v) if w == b else (u, w)
    x0, x1 = map(ball, (left, right))
    y0 = g(x0)
    slope = (g(x1)-y0)/(x1-x0)

    def line(t):
        return y0+slope*(t-x0)

    # Convex positive part of a linear interpolant is below its chord.
    # Add a uniform interpolation remainder for the smooth residual.
    count = 4096
    dx = ball((b-a)/count)
    curvature = sum(component(i, ball(b))*rates[i]**2 for i in (0, 1))
    total = arb(0)
    for i in range(count+1):
        t = ball(a)+i*dx
        total += (g(t)-line(t)).max(arb(0))*(1 if i in (0, count) else 2)
    upper = line(ball((a+b)/2))+2*dx*total+curvature*dx**2/8
    gap = upper-value(e)
    # The complement is feasible, so the lower end has the same gap.
    minimum = end(0, low)-end(1, low)
    gain = value(e)-value(Q()).max(value(Q(1, 8)))
    controls = []
    for i in (0, 1):
        ref = scalar_pulse(c, k[i], q[i], 1, (float(a), float(b)), float((a+b)/2), 4.)
        for name, edge in (("center", Q()), ("edges", Q(1, 8))):
            spans = windows(a, edge)[0]
            lo, hi = ref[name]["end_K"]
            assert end(i, spans).overlaps(ball(lo).union(ball(hi)))
        controls.append((ref["center"]["end_K"][0], ref["edges"]["end_K"][1]))
    return dict(e_s=str(e), high_s=[[str(x), str(y)] for x, y in high],
                low_s=[[str(x), str(y)] for x, y in low], low_K=str(minimum),
                high_K=str(value(e)), gain_K=str(gain), status="strict" if gain > 0 else "unresolved",
                gap_K=str(gap)), gap, controls, minimum, value(e)


def audit(k0):
    case = events(True)
    segment, = case["segments"]
    segment["conductance_W_K"][0][0] = k0
    bounds = os_physics.solve(dict(case, diagonal_reference=True))["history"][0]
    box = bounds["diagonal_reference"]["end_range_K"][:2]
    rows, gaps, refs, lows, highs = zip(*(study(j, q, (k0, .004), .002)
                             for j, q in enumerate(segment["impulses_J"])))
    for i in (0, 1):
        assert Q(box[i][0]) <= sum(r[i][0] for r in refs)
        assert Q(box[i][1]) >= sum(r[i][1] for r in refs)
    return dict(conductance_W_K=k0, impulses_J=segment["impulses_J"], diagonal_K=box,
                rays=rows, low_K=str(sum(lows)), high_K=str(sum(highs)),
                gap_K=str(sum(gaps)), passed=bool(sum(gaps) <= ball(Q(1, 10**7))))


if __name__ == "__main__":
    with ctx.workprec(160):
        for k0 in (.016, .012):
            print(json.dumps(audit(k0), allow_nan=False))
