"""Reading-independent force difference bounds from matched polynomial monitors."""
from flint import arb, arb_poly

from .line_common_phase import phase_interval
from .radial_enclosure import _real


def _chebyshev(poly):
    """Horner with x*T_j = (T_{j+1}+T_{|j-1|})/2, including j=0."""
    row = []
    for term in reversed(list(poly)):
        out = [term]+[arb(0)]*len(row)
        for j, value in enumerate(row):
            out[j+1] += value/2
            out[abs(j-1)] += value/2
        row = out
    return row


def _truncate(poly, degree):
    coeffs = _chebyshev(poly)
    x = arb_poly([0, 1])
    a, b = arb_poly([1]), x
    result = arb_poly()
    for value in coeffs[:degree+1]:
        result += a*value
        a, b = b, 2*x*b-a
    return result, coeffs[degree+1:]


def _maxima(a, b, radius):
    for j in range(max(len(a), len(b))):
        x = a[j] if j < len(a) else arb(0)
        y = b[j] if j < len(b) else arb(0)
        yield abs(phase_interval(x, y, radius)).upper()


def half_gap(*, cosine, sine, remainder_N, raw_degree, signed_degree, radius_rad,
             half_error):
    """Upper bound half the absolute response gap for two probability laws.

    The two quadratures each use a pair of polynomials A+B*rho and the
    same absolute force error budget. Assume a common phase and a common
    function |rho|<=1. Each nonconstant raw moment and every signed moment
    through its specified degree may differ by at most twice half_error.
    """
    e, r = map(_real, (half_error, radius_rad))
    rem = remainder_N if isinstance(remainder_N, arb) else _real(remainder_N)
    if (not all(type(d) is int and d >= 0 for d in (raw_degree, signed_degree))
            or not rem.is_finite() or not 0 <= e <= 1 or not rem >= 0 or not 0 <= r < arb.pi()/2
            or len(cosine) != 2 or len(sine) != 2):
        raise ValueError("invalid degrees, errors, phase radius or polynomial pairs")
    residual = rem*(1+r.sin().upper())
    sensitivity = arb(0)
    for j, degree in enumerate((raw_degree, signed_degree)):
        a, u = _truncate(cosine[j], degree)
        b, v = _truncate(sine[j], degree)
        # |T_j|<=1. Raw mass is exactly one in both spectra, while
        # the zeroth signed moment is an uncertain reading.
        residual += sum(_maxima(u, v, radius_rad), arb(0))
        weights = list(_maxima(a, b, radius_rad))
        sensitivity += sum(weights[1-j:], arb(0))
    return dict(approximation_N=residual.upper(), sensitivity_N=sensitivity.upper(),
                half_gap_N=(residual+e*sensitivity).upper())
