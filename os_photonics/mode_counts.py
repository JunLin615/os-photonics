"""Equal-prior discrimination limits for two stationary coherent field predictions."""
from math import exp, expm1, fsum, hypot, isfinite, log, log1p, sqrt

H = 6.62607015e-34
C = 299792458.


def bounds(*, distance_rate_s, seconds, target_error):
    """Risk bounds from the squared distance between square-root Poisson rates."""
    if (not all(map(isfinite, (distance_rate_s, seconds, target_error)))
            or distance_rate_s < 0 or seconds < 0 or not 0 < target_error < .5):
        raise ValueError("expected nonnegative rate and duration, risk between zero and one half")
    d = distance_rate_s*seconds
    lower = .5*exp(-d)/(1+sqrt(-expm1(-d)))
    upper = .5*exp(-d/2)
    # Invert before exponentiating so that tiny target risks do not
    # require taking a logarithm of an underflowed probability.
    necessary = (-log1p(-(1-2*target_error)**2) if target_error > .25
                 else -log(4*target_error*(1-target_error)))
    sufficient = -2*log(2*target_error)
    status = "excluded" if d < necessary else ("sufficient" if d >= sufficient else "unresolved")
    return dict(status=status, lower=lower, upper=upper, distance_rate_s=distance_rate_s,
                necessary_s=necessary/distance_rate_s if distance_rate_s else None,
                sufficient_s=sufficient/distance_rate_s if distance_rate_s else None)


def compare(*, field, difference, wavelength_nm, efficiency, reference_W, dark_s,
            seconds, target_error):
    """Orthonormal complex field A and B−A, in sqrt(W).

    Compare one total-power counter with two balanced ports matched
    to B−A. Known dark rate per detector. The universal distance cap
    applies to common coherent references and passive linear optics.
    """
    a, delta = list(map(complex, field)), list(map(complex, difference))
    if (not a or len(a) != len(delta) or not all(isfinite(abs(z)) for z in a+delta)
            or not all(map(isfinite, (wavelength_nm, efficiency, reference_W, dark_s)))
            or wavelength_nm <= 0 or not 0 < efficiency <= 1 or min(reference_W, dark_s) < 0):
        raise ValueError("expected paired finite fields, positive wavelength, efficiency and nonnegative rates")
    factor = efficiency*wavelength_nm*1e-9/(H*C)
    length = hypot(*map(abs, delta))
    power = hypot(*map(abs, a))**2
    projection = [v.conjugate()*z for v, z in zip(delta, a)]
    cross = complex(fsum(v.real for v in projection), fsum(v.imag for v in projection))
    other = hypot(*(abs(z+v) for z, v in zip(a, delta)))**2
    ceiling = length**2*factor

    def distance(left, right, change):
        denom = sqrt(left*factor+dark_s)+sqrt(right*factor+dark_s)
        return (factor*change/denom)**2 if denom else 0.

    def risk(rate):
        return bounds(distance_rate_s=rate, seconds=seconds, target_error=target_error)

    direct = distance(power, other, 2*cross.real+length**2)
    mode = cross/length if length else 0j
    balanced = 0.
    for sign in (-1, 1):
        arm = mode+sign*sqrt(reference_W)
        balanced += distance(abs(arm)**2/2, abs(arm+length)**2/2, length*(arm.real+length/2))
    if max(direct, balanced) > ceiling*(1+1e-10):
        raise ArithmeticError("unresolved distance cap")
    limit = risk(ceiling)
    return dict(power_W=[power, other], difference_W=length**2,
                minimum_s=limit["necessary_s"], risk_floor=limit["lower"],
                direct=risk(min(direct, ceiling)), balanced=risk(min(balanced, ceiling)))
