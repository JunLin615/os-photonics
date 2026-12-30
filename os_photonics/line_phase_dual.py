"""Use the average force near a possible sign change to tighten phase budgets."""
from fractions import Fraction as F

from flint import arb

from .line_common_phase import phase_interval
from .line_monitor_span import half_gap
from .line_ramp_dual import certify
from .radial_enclosure import _real


def budget(*, cosine, sine, remainder_N, transition, raw_degree, signed_degree,
           half_error, radius_rad, multiplier, panels, target=None, slopes=None):
    """Prepare uniform bounds on F, F' differences and residual F'-lambda F.

    The law is A+B*clip(x/transition,-1,1) in each quadrature, sharing
    the absolute remainder. If provided, target is a common exact raw
    moment vector (orders 0..3), and slopes gives two triples of
    monitor coefficients on the corresponding centered powers 1..3.
    """
    scale = F(multiplier)
    z = arb(str(scale))
    if (target is None) != (slopes is None):
        raise ValueError("specify both target and slopes or neither")
    m = (1, 0, 0, 0) if target is None else tuple(map(F, target))
    terms = [(0, 0, 0)]*2 if slopes is None else [tuple(map(F, row)) for row in slopes]
    if len(m) != 4 or len(terms) != 2 or any(len(row) != 3 for row in terms):
        raise ValueError("require four moments and two triples")
    rem = remainder_N if isinstance(remainder_N, arb) else _real(remainder_N)
    opts = dict(remainder_N=rem, raw_degree=raw_degree, signed_degree=signed_degree,
                half_error=half_error, radius_rad=radius_rad)
    dc, ds = sine, [-a for a in cosine]
    c = half_gap(cosine=cosine, sine=sine, **opts)["half_gap_N"]
    k = half_gap(cosine=dc, sine=ds, **opts)["half_gap_N"]
    residual = []
    for original, derivative, row in zip((cosine, sine), (dc, ds), terms):
        coeffs = [-sum(a*b for a, b in zip(m[1:], row)), *row, 0]
        pair = [b-z*a for a, b in zip(original, derivative)]
        # No fourth reading required: its coefficient is zero.
        residual.append(certify(response=pair, target=m, transition=transition,
                                ramp=transition, red=0, coefficients=coeffs,
                                panels=panels, remainder=rem*(1+abs(z))))
    r = abs(phase_interval(*residual, radius_rad)).upper()
    return dict(common_N=c, derivative_gap_N_rad=k, residual_N_rad=r,
                abs_multiplier_rad=abs(z).upper())


def excludes(bounds, *, half_separation_rad, floor_N):
    """Sufficient condition against a strict reversal, both offsets in radius."""
    d, floor = map(_real, (half_separation_rad, floor_N))
    if not 0 <= d < arb.pi()/2 or not floor >= 0:
        raise ValueError("invalid half separation or floor")
    factor = bounds["abs_multiplier_rad"]*d.tan()
    gap = bounds["common_N"]+d.sin()*(bounds["residual_N_rad"]
                                      +factor*bounds["derivative_gap_N_rad"])
    return factor <= 1 and gap <= floor
