"""Balanced two-beam dark-port response for a common pump calibration."""
from fractions import Fraction as Q
from math import ceil, floor

from .film_loads import _finite, _vector
from .patch_loads import _upper


_PI = Q("3.141592653589793238462643383279502884")
_SCALE = 1 << 96


def _sin_pi(x):
    """Enclose sin(pi*x) at a rational number of half turns."""
    x %= 2
    if x > 1:
        lo, hi = _sin_pi(x-1)
        return -hi, -lo
    x = min(x, 1-x)
    if x == 0:
        return Q(0), Q(0)
    if x == Q(1, 2):
        return Q(1), Q(1)
    # Round down on a dyadic grid. The omitted angle including the pi
    # truncation is < 2 grid steps, also bounding the sine perturbation.
    a = Q(floor(x*_PI*_SCALE), _SCALE)
    term = total = a
    for n in range(3, 32, 2):
        term *= -a*a/(n*(n-1))
        total += term
    # Alternating at a <= pi/2. The next term is positive.
    end = total-term*a*a/(32*33)
    return Q(floor(total*_SCALE), _SCALE), min(Q(1), Q(ceil(end*_SCALE)+2, _SCALE))


def _sine(a, b):
    a, b = sorted((a, b))
    if b-a >= 2:
        return -1, 1
    u, v = _sin_pi(a), _sin_pi(b)
    def contains(x):
        return ceil((a-x)/2) <= floor((b-x)/2)
    return (-1 if contains(Q(-1, 2)) else min(u[0], v[0]),
            1 if contains(Q(1, 2)) else max(u[1], v[1]))


def _interval(lo, hi):
    return [-_upper(-lo), _upper(hi)]


def patch_fringe(*, full_opd_m, retained_opd_m, wavelength_nm, bias_turns,
                 pump_gain, subdivisions=1):
    """Bound full minus retained dark-port fractions at a shared pump gain.

    Each OPD is a signed differential path at unit pump gain. The static
    phase bias in cycles is common to both experiments. The gain scales
    all pump-induced OPDs, never the probe power or the bias.
    """
    if not all(map(_finite, (full_opd_m, retained_opd_m))):
        raise ValueError("need finite differential OPDs")
    f, r = Q(full_opd_m), Q(retained_opd_m)
    return _bound(dict(full=(f, f), retained=(r, r), sum=(f+r, f+r), omitted=(f-r, f-r)),
                  wavelength_nm, bias_turns, pump_gain, subdivisions)


def patch_fringe_box(*, source, footprint, retained, flux_W_m2, traction_Pa, sensitivity,
                     wavelength_nm, bias_turns, pump_gain, subdivisions=1):
    """Propagate a shared linear differential OPD calibration through both ports."""
    from .patch_observable import _responses

    if sensitivity["unit"] != "m":
        raise ValueError("sensitivity must report differential OPD in m")
    readout, bounds = _responses(source=source, footprint=footprint, retained=retained,
                                 flux_W_m2=flux_W_m2, traction_Pa=traction_Pa,
                                 sensitivity=sensitivity, include_sum=True)
    fringe = _bound(bounds, wavelength_nm, bias_turns, pump_gain, subdivisions)
    if fringe is None:
        return dict(status="unresolved", readout=readout, fringe=None)
    return dict(status="computed", readout=readout, fringe=fringe,
                opd_intervals_m={k: _interval(*v) for k, v in bounds.items()})


def _bound(bounds, wavelength_nm, bias_turns, pump_gain, subdivisions):
    if (not all(map(_finite, (wavelength_nm, bias_turns)))
            or wavelength_nm <= 0 or not _vector(pump_gain, 2)
            or not 0 <= pump_gain[0] <= pump_gain[1]
            or type(subdivisions) is not int or subdivisions < 1):
        raise ValueError("need finite OPDs and bias, positive wavelength, ordered nonnegative "
                         "gain limits and positive integer subdivisions")
    if bounds["full"] is None:
        return None
    a, b = map(Q, pump_gain)
    scale = Q(10**9)/Q(wavelength_nm)
    bias = Q(bias_turns)

    def sine(key, offset, x, y):
        values = [offset+g*d*scale for d in bounds[key] for g in (x, y)]
        return _sine(min(values), max(values))

    def port(key):
        l, h = sine(key, bias, a, b)
        return (0 if l <= 0 <= h else min(l*l, h*h), max(l*l, h*h))

    full, retained = port("full"), port("retained")
    lower, upper = full[0]-retained[1], full[1]-retained[0]
    lo, hi = 1, -1
    step = (b-a)/subdivisions
    for i in range(subdivisions):
        x, y = a+i*step, a+(i+1)*step
        # sin² A - sin² B = sin(A+B) sin(A-B)
        sums = sine("sum", 2*bias, x, y)
        gaps = sine("omitted", 0, x, y)
        products = [u*v for u in sums for v in gaps]
        lo, hi = min(lo, *products), max(hi, *products)
    return dict(full_fraction=_interval(*full), retained_fraction=_interval(*retained),
                independent_delta=_interval(lower, upper),
                shared_delta=_interval(max(lo, lower), min(hi, upper)))
