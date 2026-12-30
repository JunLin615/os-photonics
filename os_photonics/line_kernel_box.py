"""Signed broadening with one mixing fraction and local wavelength biases."""
from fractions import Fraction
from math import comb
from flint import arb, arb_poly
from .radial_enclosure import _real


def curves(model, points, bias_range):
    """At each incident atom form the two bias-endpoint polynomials in q."""
    low, high = map(_real, bias_range)
    if not (Fraction(bias_range[0]) <= Fraction(bias_range[1]) and abs(3*low) <= 1 and abs(3*high) <= 1):
        raise ValueError("require a nonnegative density at each bias endpoint")
    c = model["coefficients_N"]
    if not c or not points:
        raise ValueError("require a polynomial and support points")
    n = (len(c)+2)//2
    nodes = [arb.legendre_p_root(n, j, weight=True) for j in range(n)]

    def at(t):
        if not -1 <= t <= 1:
            raise ValueError("normalized support outside [-1,1]")
        sign = (t > 0)-(t < 0)
        x = arb(str(t))
        base, slope = arb_poly(), arb_poly()
        for u, w in nodes:
            y = arb_poly([x, u-x])
            a = b = arb_poly()
            for value in reversed(c[1:]):
                a, b = 2*y*a-b+value, a
            term = (y*a-b+c[0])*(w/2)
            base += term
            slope += term*(3*sign*u)
        return base+slope*low, base+slope*high

    return {t: at(t) for t in points}


def controls(poly, left, right, degree):
    """Power coefficients on the local unit interval to Bernstein ordinates."""
    if degree < poly.degree():
        raise ValueError("insufficient Bernstein degree")
    local = poly(arb_poly([left, right-left]))
    return [sum((local[j]*comb(i, j)/comb(degree, j) for j in range(i+1)), arb(0))
            for i in range(degree+1)]


def envelope(curve, weights, mixing_range, remainder_N):
    """One q shared across support, with a separate bias per wavelength."""
    lo, hi = map(_real, mixing_range)
    if (not 0 <= Fraction(mixing_range[0]) <= Fraction(mixing_range[1]) <= 1
            or not remainder_N >= 0 or not curve):
        raise ValueError("require a calibrated mixing interval and nonnegative force tail")
    degree = max(0, max(p.degree() for pair in curve.values() for p in pair))
    coefficients = [arb(0)]*(degree+1)
    total = arb(0)
    for t, mass in weights.items():
        weight = arb(str(mass))
        total += abs(weight)
        x, y = [controls(p, lo, hi, degree) for p in curve[t]]
        coefficients = [c+weight*a.union(b) for c, a, b in zip(coefficients, x, y)]
    hull = coefficients[0]
    for c in coefficients[1:]:
        hull = hull.union(c)
    return hull+arb(0, total*remainder_N)


def bias_vertices(points, bias_range, slope):
    """All vertices of a small bounded Lipschitz chain, in increasing support order."""
    from fractions import Fraction as F
    from functools import lru_cache
    from itertools import product

    t = tuple(sorted(map(F, points)))
    low, high = map(F, bias_range)
    rate = F(slope)
    if (not t or len(set(t)) != len(t) or t[0] < -1 or t[-1] > 1
            or not -1 <= 3*low <= 3*high <= 1 or rate < 0):
        raise ValueError("require distinct normalized support, valid bias range and nonnegative slope")
    steps = [rate*(b-a) for a, b in zip(t, t[1:])]

    @lru_cache(None)
    def tails(i):
        if i == len(t):
            return {()}
        choices = set()
        for j in range(i+1, len(t)+1):
            # Within a connected block every edge constraint is tight.
            # At least one value touches a box boundary. This translates
            # either the minimum or maximum of the block to that bound.
            if j > i+1 and steps[j-2] > high-low:
                break
            for directions in product((-1, 1), repeat=j-i-1):
                offsets = [F(0)]
                for k, s in enumerate(directions, i):
                    offsets.append(offsets[-1]+s*steps[k])
                if max(offsets)-min(offsets) <= high-low:
                    for shift in (low-min(offsets), high-max(offsets)):
                        choices.add(tuple(shift+x for x in offsets))
        return {block+suffix for block in choices for suffix in tails(i+len(block))
                if not suffix or abs(suffix[0]-block[-1]) <= steps[i+len(block)-1]}

    if rate == 0 or low == high:
        return sorted({(low,)*len(t), (high,)*len(t)})
    return sorted(tails(0))


def challenge(*, basis, spectra, floor, bias_range, mixing_range, slope=None, width_range=None,
              phase_radius_rad=None):
    """Sensitivity of two already checked spectra. Keep the original monitor fit."""
    from .line_metamer import spectrum
    from .line_readback import render_force

    if any(not isinstance(r, (list, tuple)) or len(r) != 2 for r in (bias_range, mixing_range)):
        raise ValueError("require two endpoints for each challenge range")
    if (slope is None) != (width_range is None) or (phase_radius_rad is not None and slope is None):
        raise ValueError("supply both slope and width range")
    first, second = [spectrum(item["positions"], item["masses"]) for item in spectra]
    points = sorted(set(first) | set(second))
    diff = {t: second.get(t, 0)-first.get(t, 0) for t in points}
    profiles = []
    for model in basis:
        if slope is None:
            kernel = curves(model, points, bias_range)
            a, b, shared = [envelope(kernel, s, mixing_range, model["remainder_N"])
                            for s in (first, second, diff)]
        else:
            def responses(coefficients):
                table = slope_table(dict(model, coefficients_N=coefficients), points, mixing_range)
                return [width_envelope(table, s, model["remainder_N"], bias_range=bias_range,
                                       slope=slope, width_range=width_range)
                        for s in (first, second, diff)]

            values = responses(model["coefficients_N"])
            if phase_radius_rad is not None:
                from .line_common_phase import phase_interval
                if "quadrature_N" not in model:
                    raise ValueError("prepare the phase quadrature before varying the offset")
                shifted = responses(model["quadrature_N"])
                values = [phase_interval(x, y, phase_radius_rad) for x, y in zip(values, shifted)]
            a, b, shared = values
        text, signs = render_force([a, b], floor)
        status = "unresolved" if 0 in signs else "opposite" if signs[0] != signs[1] else "same"
        profiles.append(dict(status=status, signs=signs, force_N=text,
                             shared_difference_N=shared.str(more=True),
                             independent_difference_N=(b-a).str(more=True)))
    report = dict(status="bounded", bias_range=bias_range, mixing_range=mixing_range, profiles=profiles)
    if phase_radius_rad is not None:
        report.update(phase_radius_rad=phase_radius_rad)
    if slope is not None:
        report.update(slope=slope, width_range=width_range)
    return report


def slope_table(model, points, mixing_range):
    """Bernstein controls for intercept and signed response per unit bias."""
    t = sorted(map(Fraction, points))
    lo, hi = map(Fraction, mixing_range)
    if not 0 <= lo <= hi <= 1 or len(set(t)) != len(t):
        raise ValueError("require distinct points and a physical mixing interval")
    degree = len(model["coefficients_N"])-1
    kernel = curves(model, t, [0, ".25"])

    def row(p):
        return controls(p, arb(str(lo)), arb(str(hi)), degree)

    return {x: (row(a), row(4*(b-a))) for x, (a, b) in kernel.items()}


def slope_envelope(table, weights, remainder_N, *, bias_range, slope, half_width=0):
    """Bound force for signed masses, common q and a Lipschitz bias profile.

    half_width g replaces sign(t) by clip(t/g, -1, 1) for positive g.
    The slope bound is on b before multiplication by that factor.
    """
    from .line_support import maximize_bias

    g = Fraction(half_width)
    lo, hi = map(Fraction, bias_range)
    if not table or not g >= 0 or not remainder_N >= 0 or not weights.keys() <= table.keys():
        raise ValueError("require complete controls, nonnegative width and tail")
    points = sorted(table)
    mass = [arb(str(weights.get(t, 0))) for t in points]
    scale = [m*arb(str(min(1, abs(t)/g))) if g else m for t, m in zip(points, mass)]
    bound = arb(str(max(abs(lo), abs(hi))))
    hull = None
    for i in range(len(table[points[0]][0])):
        base = sum(m*table[t][0][i] for t, m in zip(points, mass))
        costs = [s*table[t][1][i] for t, s in zip(points, scale)]
        # Optimize exact dyadic midpoints. Charge the full radius of each
        # discarded coefficient against its largest possible bias magnitude.
        mid = [Fraction(str(c.mid().fmpq())) for c in costs]
        error = bound*sum(c.rad() for c in costs)
        upper = maximize_bias(points, mid, (lo, hi), slope)[0]
        lower = -maximize_bias(points, [-m for m in mid], (lo, hi), slope)[0]
        value = base+arb(str(lower)).union(arb(str(upper)))+arb(0, error)
        hull = value if hull is None else hull.union(value)
    return hull+arb(0, sum(map(abs, mass))*remainder_N)

def width_envelope(table, weights, remainder_N, *, bias_range, slope, width_range):
    """Allow an unknown common center-response half-width on a closed interval."""
    low, high = map(Fraction, width_range)
    if not 0 <= low <= high:
        raise ValueError("require ordered nonnegative widths")
    # For fixed q and b, between support knots each mass contributes
    # either a constant or an affine function of 1/g. The first segment
    # starting at g=0 is constant, including the zero-wavelength-offset atom.
    knots = {low, high} | {abs(t) for t in table if low < abs(t) < high}
    hull = None
    for width in sorted(knots):
        value = slope_envelope(table, weights, remainder_N, bias_range=bias_range,
                               slope=slope, half_width=width)
        hull = value if hull is None else hull.union(value)
    return hull
