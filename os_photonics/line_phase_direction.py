"""Synchronous unit phases from count-difference directions only."""
from math import asin, atan2, hypot, isfinite, sin, pi, ulp

from .probe_counts import infer


def difference(first, second, gain, dark):
    """Sharp interval for ideal arm difference with bounded dark mismatch."""
    def maximum(a, b):
        # Increase the first mean and decrease its gain. Its own dark
        # should be zero since subtracting a common dark hurts that arm
        # more than the opposite arm at the larger gain.
        return a[1]/(1-gain)-max(0, b[0]-dark)/(1+gain)
    return -maximum(second, first), maximum(first, second)


def _angle(center, bounds, gain, dark):
    x = difference(bounds[0], bounds[1], gain, dark)
    y = difference(bounds[3], bounds[2], gain, dark)
    if x[0] <= 0 <= x[1] and y[0] <= 0 <= y[1]:
        return pi
    corners = [complex(u, v)*center.conjugate() for u in x for v in y]
    if any(z.real <= 0 for z in corners):
        return pi
    return max(atan2(abs(z.imag), z.real) for z in corners)+64*ulp(1.)


def directions(*, counts, photons, pilot_counts, pilot_photons, alpha,
               differential_rad, timing=None, arm_errors=None, arm_box=False):
    """Allow independent positive scales for signal and pilot quadratures.

    The four arms in one row must share a common positive scale, with
    equal additive dark means in each opposed pair. The photon fields
    are positive nominal metadata and do not normalize the differences.
    """
    if (timing is not None or len(counts) != len(pilot_counts)
            or not 0 <= differential_rad < float("inf")
            or not all(0 < x < float("inf") for x in (photons, pilot_photons))):
        raise ValueError("require aligned synchronous quadratures and positive nominal doses")
    gain, dark = 0., 0.
    if type(arm_box) is not bool or (arm_box and arm_errors is None):
        raise ValueError("arm box requires explicit detector error bounds")
    if arm_errors is not None:
        if (not isinstance(arm_errors, dict) or set(arm_errors) != {"efficiency_ppm", "dark_difference"}
                or any(type(v) not in (float, int) or not 0 <= v < float("inf") for v in arm_errors.values())
                or arm_errors["efficiency_ppm"] >= 10**6):
            raise ValueError("require bounded arm efficiency and pair dark difference")
        gain = arm_errors["efficiency_ppm"]/10**6
        dark = arm_errors["dark_difference"]

    def extra(bounds):
        # For actual Poisson means m_i=(1+e_i) s_i+d_i,
        # |sum(sign_i e_i s_i)| <= gain sum(m_i)/(1-gain).
        sums = [bounds[i][1]+bounds[i+1][1] for i in (0, 2)]
        return hypot(*(gain*x/(1-gain)+dark for x in sums))/2

    signal = infer(counts=counts, photons=1, alpha=alpha/2)
    pilot = infer(counts=pilot_counts, photons=1, alpha=alpha/2)
    centers, errors = [], []
    for i, (z, e, a, r) in enumerate(zip(signal["centers"], signal["errors"], pilot["centers"], pilot["errors"])):
        e += extra(signal["intervals"][i])
        r += extra(pilot["intervals"][i])
        # infer's pair differences at unit denominator enclose a positive
        # multiple of each unit phasor. Use tangents from zero, avoiding
        # any unit-modulus restriction on the raw magnitudes.
        e += 16*ulp(max(1., abs(z), e))
        r += 16*ulp(max(1., abs(a), r))
        if not isfinite(abs(a)+abs(z)+e+r) or abs(z) <= e or abs(a) <= r:
            return dict(status="unresolved")
        signal_half = asin(min(1., e/abs(z)))
        pilot_half = asin(min(1., r/abs(a)))
        if arm_box:
            signal_half = min(signal_half, _angle(z, signal["intervals"][i], gain, dark))
            pilot_half = min(pilot_half, _angle(a, pilot["intervals"][i], gain, dark))
        half = min(pi, signal_half+pilot_half+differential_rad)
        centers.append((z/abs(z))*(a.conjugate()/abs(a)))
        errors.append(2*sin(half/2)+64*ulp(1.))
    return dict(status="outer_bound", centers=centers, errors=errors)
