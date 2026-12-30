"""Coherent mode projection and harmonic power at two balanced output ports."""
from math import exp, lgamma, log, pi, isfinite

from .film_loads import _finite


def _spectrum(arm, k, sidebands, analyzer=None):
    import numpy as np
    from scipy.special import jv

    orders = np.arange(-sidebands, sidebands+1)
    weights = np.asarray(arm["weights"])
    static = np.asarray(arm["static_m"])
    dynamic = np.asarray(arm["modulation_m"])
    if (weights.ndim != 1 or static.shape != weights.shape or dynamic.shape != weights.shape
            or weights.dtype.kind not in "fiu" or static.dtype.kind not in "fiu"
            or dynamic.dtype.kind not in "fiuc" or not all(np.isfinite(x).all()
                for x in (weights, static, dynamic))
            or np.any(weights < 0) or abs(weights.sum()-1.) > 1e-12):
        raise ValueError("need normalized nonnegative weights and finite path samples")
    weights = weights.astype(float)
    weights /= weights.sum()
    if analyzer is not None:
        mode = np.asarray(analyzer, complex)
        if (mode.shape != weights.shape or not np.isfinite(mode).all()
                or abs(weights @ abs(mode)**2-1.) > 1e-12):
            raise ValueError("need one unit-norm analyzer in the probe quadrature")
        weights = weights*mode.conj()
    beta = k*np.abs(dynamic.astype(complex))
    z = float(beta.max())/2
    ratio = z/(sidebands+2)
    if ratio >= 1.:
        raise ValueError("increase sidebands to resolve phase excursions")
    # |J_n(2z)| <= z^n/n! for real z. Majorize both omitted sides.
    if z:
        log_tail = log(2)+(sidebands+1)*log(z)-lgamma(sidebands+2)-log(1-ratio)
        if log_tail > 350:
            raise ValueError("increase sidebands for a finite power budget")
        tail = max(exp(log_tail), np.nextafter(0., 1.))
    else:
        tail = 0.
    phase = np.outer(np.angle(dynamic)+pi/2, orders)
    coeff = jv(orders, beta[:, None])*np.exp(1j*phase)
    return (weights*np.exp(1j*k*static)) @ coeff, tail


def _power(field, harmonics):
    import numpy as np

    values = [np.vdot(field, field).real]
    values.extend(2*np.vdot(field[:-n], field[n:]) for n in range(1, harmonics+1))
    return np.array(values)


def guided_fringe(*, arm_a, arm_b, wavelength_nm, bias_turns, sidebands, harmonics):
    """Return fractions of total power for two equal, phase-only probe arms.

    Each arm supplies normalized quadrature weights, static_m and complex
    peak modulation_m of the reflected path under exp(+i Omega t).
    Apply the static bias to B. Each port returns DC and complex peak
    harmonics through the requested order, plus a field truncation budget.
    """
    import numpy as np

    if (not _finite(wavelength_nm) or wavelength_nm <= 0 or not _finite(bias_turns)
            or type(sidebands) is not int or sidebands < 0 or type(harmonics) is not int
            or not 0 <= harmonics <= 2*sidebands):
        raise ValueError("need positive wavelength and supported integer harmonic orders")
    k = 2*pi*1e9/wavelength_nm
    if not isfinite(k):
        raise ValueError("nonfinite optical wavenumber")

    a, ta = _spectrum(arm_a, k, sidebands)
    b, tb = _spectrum(arm_b, k, sidebands)
    b *= np.exp(2j*pi*(bias_turns % 1))

    dark = _power((a-b)/2, harmonics)
    bright = _power((a+b)/2, harmonics)
    rejected = -dark-bright
    rejected[0] += 1
    if not np.isfinite(rejected).all():
        raise ValueError("nonfinite fringe response")
    delta = (ta+tb)/2
    error = delta*(2+delta)

    def report(values):
        return dict(dc=float(values[0].real), peak=values[1:].tolist())

    return dict(sidebands=sidebands, dark=report(dark), bright=report(bright), rejected=report(rejected),
                port_tail=dict(dc=error, peak=2*error))


def guided_homodyne(*, arm, analyzer, local_field, wavelength_nm, sidebands):
    """Mix one normalized coherent projection with a stationary local oscillator.

    Supply complex analyzer values relative to the probe mode. Its weighted
    conjugate projects the reflected field. local_field is the complex
    oscillator amplitude relative to the input probe. Output powers are
    normalized to probe power alone, with dark = difference and bright = sum.
    """
    import numpy as np

    if (not _finite(wavelength_nm) or wavelength_nm <= 0 or type(sidebands) is not int
            or sidebands < 0 or analyzer is None or not isinstance(local_field, (float, complex, int))
            or not np.isfinite(local_field)):
        raise ValueError("need a finite local oscillator, analyzer and valid optical parameters")
    k = 2*pi*1e9/wavelength_nm
    if not isfinite(k):
        raise ValueError("nonfinite optical wavenumber")
    field, delta = _spectrum(arm, k, sidebands, analyzer)
    # A normalized projection has magnitude at most one by Cauchy-Schwarz.
    error = delta*(1+abs(local_field)+delta/2)
    result = dict(sidebands=sidebands, port_tail=dict(dc=error, peak=2*error))
    for sign, name in ((1, "bright"), (-1, "dark")):
        mixed = field.copy()
        mixed[sidebands] += sign*local_field
        values = _power(mixed, 2*sidebands)/2
        if not np.isfinite(values).all() or not isfinite(error):
            raise ValueError("nonfinite homodyne response")
        result[name] = dict(dc=float(values[0].real), peak=values[1:].tolist())
    return result
