"""Piecewise-linear complementary monitors tailored to a given force kernel."""
from fractions import Fraction as F
from bisect import bisect_right

from flint import arb, arb_poly

from .radial_enclosure import _real


def design(*, response, transition, panels, bits, remainder_N):
    """Design one splitter and enclose reconstruction error for any unit spectrum.

    The kernel on [-1,1] is A(x)+clip(x/g,-1,1)*B(x) with g=transition
    and absolute remainder_N. Interpolate red ticks linearly in x.
    The returned scales and knots are rational and errors upper bounds.
    """
    g = F(transition)
    rem = remainder_N if isinstance(remainder_N, arb) else _real(remainder_N)
    if (g <= 0 or not rem.is_finite() or not rem >= 0 or type(panels) is not int
            or panels < 1 or type(bits) is not int or not 1 <= bits <= 64):
        raise ValueError("invalid ramp, remainder, panel count or quantization")
    points = {F(2*j, panels)-1 for j in range(panels+1)}
    nodes = sorted(points | ({-g, g} if g < 1 else set()))
    a, b = response
    values = []
    for x in nodes:
        t = arb(str(x))
        rho = max(-1, min(1, x/g))
        values.append(a(t)+arb(str(rho))*b(t))
    samples = [F(str(v.mid().fmpq())) for v in values]
    offset = min(samples)
    span = max(samples)-offset
    levels = 2**bits-1
    ticks = [round((v-offset)*levels/span) if span else 0 for v in samples]
    node_error = max(abs(v-arb(str(offset+span*t/levels))).upper() for v, t in zip(values, ticks))
    # Each segment lies entirely in a single polynomial piece.
    ramp = arb_poly([0, arb(str(1/g))])
    curvature = [(a+rho*b).derivative().derivative() for rho in (-1, ramp, 1)]
    error = arb(0)
    slope = F(0)
    for j, (left, right) in enumerate(zip(nodes, nodes[1:])):
        index = 0 if right <= -g else 2 if left >= g else 1
        u = arb(str(left)).union(arb(str(right)))
        local = abs(curvature[index](u))*arb(str((right-left)**2/8))
        error = max(error, local.upper())
        slope = max(slope, F(abs(ticks[j+1]-ticks[j]), levels)/(right-left))

    def upper(value):
        return str(value.upper().fmpq())

    return dict(nodes=list(map(str, nodes)), levels=levels, ticks=ticks,
                offset_N=str(offset), span_N=str(span), slope=str(slope),
                node_error_N=upper(node_error), interpolation_N=upper(error),
                error_N=upper(node_error+error+rem))


def red(table, x):
    """Evaluate a design result in exact normalized spectral coordinates."""
    t = F(x)
    nodes = list(map(F, table["nodes"]))
    if not nodes[0] <= t <= nodes[-1]:
        raise ValueError("outside spectral support")
    i = min(bisect_right(nodes, t)-1, len(nodes)-2)
    w = (t-nodes[i])/(nodes[i+1]-nodes[i])
    return ((1-w)*table["ticks"][i]+w*table["ticks"][i+1])/table["levels"]


def half_gap_N(*, cosine, sine, radius_rad, half_error, shift):
    """Bound half the force difference at a common phase for two matched records.

    The absolute red fraction difference per splitter is at most twice
    half_error. Either splitter can drift by shift in normalized coordinates,
    with its end response held constant outside the band.
    """
    r = _real(radius_rad)
    e, d = F(half_error), F(shift)
    if not 0 <= r < arb.pi()/2 or not 0 <= e <= 1 or d < 0:
        raise ValueError("invalid phase radius, reading error or spectral shift")

    def bound(table):
        radius = min(F(1, 2), e+d*F(table["slope"]))
        return arb(str(F(table["error_N"])+radius*F(table["span_N"])))

    return (bound(cosine)+r.sin()*bound(sine)).upper()
