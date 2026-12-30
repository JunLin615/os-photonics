"""Uniform monitor-coordinate errors with identical apparent spectra."""
from bisect import bisect_left, bisect_right
from fractions import Fraction as F

from flint import arb, arb_poly

from .line_common_phase import phase_interval
from .radial_enclosure import _real


def slope(*, cosine, sine, remainder_N, transition, radius_rad, panels):
    """Bound force change per normalized coordinate plus uniform tail.

    Both candidates share the exact apparent law and phase offset.
    Each true coordinate can differ from its apparent coordinate by at
    most d, staying inside [-1,1]. Half the absolute force difference
    is bounded by d*slope_N + residual_N. No tail derivative is used.
    """
    nodes, values, rem = _slopes(cosine, sine, remainder_N, transition, radius_rad, panels)
    return dict(slope_N=max(values), residual_N=rem)


def _slopes(cosine, sine, remainder_N, transition, radius_rad, panels):
    g = F(transition)
    r = _real(radius_rad)
    rem = remainder_N if isinstance(remainder_N, arb) else _real(remainder_N)
    if (g <= 0 or type(panels) is not int or panels <= 0 or not rem.is_finite()
            or not rem >= 0 or not 0 <= r < arb.pi()/2):
        raise ValueError("invalid transition, panels, force remainder or phase radius")
    knots = {F(2*i, panels)-1 for i in range(panels+1)}
    nodes = sorted(knots | ({-g, g} if g < 1 else set()))
    ramp = arb_poly([0, arb(str(1/g))])
    parts = [[(a+rho*b).derivative() for a, b in (cosine, sine)] for rho in (-1, ramp, 1)]
    limits = []
    for lo, hi in zip(nodes, nodes[1:]):
        a, b = parts[0 if hi <= -g else 2 if lo >= g else 1]
        x = arb(str(lo)).union(arb(str(hi)))
        local = phase_interval(a(x), b(x), radius_rad)
        limits.append(abs(local).upper())
    return nodes, limits, (rem*(1+r.sin().upper())).upper()


def standards(*, cosine, sine, remainder_N, transition, radius_rad, panels,
              anchors, error, curvature):
    """Bound half the force gap under a twice differentiable wavelength map.

    Each candidate has the same apparent spectrum and phase. Independent
    standards bound the absolute normalized coordinate error at each
    anchor by error. Bound the absolute second derivative with respect
    to apparent normalized coordinate by curvature between anchors.
    Both true spectra must stay in the band. Include both band endpoints.
    """
    knots = list(map(F, anchors))
    e, b = map(F, (error, curvature))
    if (not knots or knots[0] != -1 or knots[-1] != 1
            or knots != sorted(set(knots)) or min(e, b) < 0):
        raise ValueError("expected ordered anchors covering [-1,1] and nonnegative errors")
    nodes, slopes, rem = _slopes(cosine, sine, remainder_N, transition, radius_rad, panels)
    heights = [_segment(nodes, slopes, u, v, e, b) for u, v in zip(knots, knots[1:])]
    gap = max(heights)
    worst = max(e+b*(v-u)**2/8 for u, v in zip(knots, knots[1:]))
    return dict(max_shift=worst, global_N=(arb(str(worst))*max(slopes)+rem).upper(),
                local_N=(gap+rem).upper())


def _segment(nodes, slopes, u, v, e, b):
    apparent = [u, *nodes[bisect_right(nodes, u):bisect_left(nodes, v)], v]
    gap = arb(0)
    for lo, hi in zip(apparent, apparent[1:]):
        # Interpolation residual peaks nearest the anchor midpoint.
        t = min(hi, max(lo, (u+v)/2))
        d = e+b*(v-t)*(t-u)/2
        # The full segment between the two true coordinates lies here.
        left = max(0, bisect_right(nodes, lo-d)-1)
        right = min(len(slopes), bisect_left(nodes, hi+d))
        gap = max(gap, (arb(str(d))*max(slopes[left:right])).upper())
    return gap


def placement(*, cosine, sine, remainder_N, transition, radius_rad, panels,
              candidates, error, curvature, floor_N):
    """Find the fewest candidate standards passing the local sufficient test.

    Supply ordered positions including both endpoints and the settings of
    standards(). Returned edges are pairs of zero-based candidate indices
    whose entire intervening apparent interval passes on its own.
    """
    knots = list(map(F, candidates))
    e, b = map(F, (error, curvature))
    floor = _real(floor_N)
    if (not knots or knots[0] != -1 or knots[-1] != 1 or not floor >= 0
            or knots != sorted(set(knots)) or min(e, b) < 0):
        raise ValueError("invalid candidate list, floor or calibration")
    nodes, slopes, rem = _slopes(cosine, sine, remainder_N, transition, radius_rad, panels)
    best = {0: [0]}
    edges = []
    for j, v in enumerate(knots):
        for i, u in enumerate(knots[:j]):
            gap = (_segment(nodes, slopes, u, v, e, b)+rem).upper()
            if gap <= floor:
                edges.append((i, j))
                if i in best and (j not in best or len(best[i])+1 < len(best[j])):
                    best[j] = best[i]+[j]
    path = best.get(len(knots)-1)
    if path is None:
        return dict(status="unresolved", edges=edges)
    return dict(status="sufficient", indices=path, anchors=[str(knots[i]) for i in path], edges=edges)
