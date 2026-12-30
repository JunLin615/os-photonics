"""Clock and amplitude errors in an infinite 13AC rectangular pulse train."""
from .guided_burst import _impulse, _windows
from .guided_illuminated import _gains


def _durations(period, on, jitter):
    if any(type(x) is not int or x < 0 for x in (period, on, jitter)):
        raise ValueError("nonnegative integer durations required")
    if not period or on+2*jitter > period:
        raise ValueError("positive period and nonoverlapping pulse envelopes required")
    occupied = on+2*jitter if on else 0
    return occupied, min(on, 2*jitter), occupied-on


def compare(*, period_ns, on_ns, peak_mW, jitter_ns, amplitude_ppm,
            segments=64, bits=96):
    """Compare any two-sided jittered history to the nominal periodic orbit."""
    from flint import arb, ctx
    lengths = _durations(period_ns, on_ns, jitter_ns)
    if (any(type(x) is not int or x < 0 for x in (peak_mW, amplitude_ppm, segments, bits))
            or amplitude_ppm > 10**6 or not segments or bits < 64):
        raise ValueError("check integer power, amplitude tolerance, cells and precision")
    with ctx.workprec(bits):
        impulse, gains = _impulse(bits), _gains(segments, bits)
        if impulse is None or gains is None:
            return dict(status="unresolved")
        heat, feedback, _, local, cells, total, peak = gains
        power = arb(peak_mW)/1000
        delta = arb(amplitude_ppm)/10**6
        occupied, lost, added = lengths

        def window(ns, maximum=peak, mass=total):
            return _windows(maximum, mass, impulse, arb(ns)/10**9, arb(period_ns)/10**9, 0)

        def ratio(ns):
            return feedback.min(window(ns, local, sum(cells)))

        nominal = (power*ratio(on_ns)).upper()
        perturbed = (power*(1+delta)*ratio(occupied)).upper()
        rise = (power*(1+delta)*heat.min(window(occupied))).upper()
        if not all(x.is_finite() for x in (nominal, perturbed, rise)):
            return dict(status="unresolved_numerical")
        row = dict(status="unresolved", occupied_ns=occupied, lost_ns=lost,
                   added_ns=added, nominal_ratio=str(nominal),
                   perturbed_ratio=str(perturbed), rise_K=str(rise), difference_K=None)
        if nominal < 1 and perturbed < 1 and rise < 20:
            # Apply nominal feedback to the profile difference. The remaining
            # drive mismatch acts on the perturbed profile.
            phase = heat.min(window(lost).max(window(added)))
            amplitude = delta*heat.min(window(occupied))
            bound = (power*(phase+amplitude)/(1-nominal)).min(rise).upper()
            row.update(status="unique_bounded", difference_K=str(bound))
        return row
