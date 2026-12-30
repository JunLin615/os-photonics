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


def _prefixes(period, on, jitter):
    """Each triple gives first duration, second start age and second duration."""
    occupied, lost, added = _durations(period, on, jitter)
    width = min(on, jitter)
    return ((on, period-occupied+on, min(on, occupied-on)),
            (width, period-on+width, lost-width),
            (width, period-occupied+width, min(width, added-width)))


def _packed(maximum, mass, impulse, lengths, period):
    """Bound the zero-shift integral by two recent blocks and a tail."""
    from flint import arb
    first, delay, second = [arb(n)/10**9 for n in lengths]
    direct, energy = impulse
    rate = 24000
    recent = direct*maximum*(-(-rate*first).expm1())/rate
    if second > 0:
        # Positive second length implies a strictly positive first length.
        extra = direct*maximum*(-rate*delay).exp()*(-(-rate*second).expm1())/rate
        recent += extra.min(energy*mass*second*(-22000*delay).exp()/delay)
    window = arb(period)/10**9
    tail = -energy*mass*((first+second)/window)*(-(-22000*window).expm1()).log()
    return recent+tail


def compare(*, period_ns, on_ns, peak_mW, jitter_ns, amplitude_ppm,
            segments=64, bits=96, packed=False):
    """Compare any two-sided jittered history to the nominal periodic orbit."""
    from flint import arb, ctx
    if type(packed) is not bool:
        raise ValueError("packed must be boolean")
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

        def envelope(index, maximum=peak, mass=total):
            previous = window(lengths[index], maximum, mass)
            if not packed:
                return previous
            blocks = _prefixes(period_ns, on_ns, jitter_ns)[index]
            return previous.min(_packed(maximum, mass, impulse, blocks, period_ns))

        def ratio(ns):
            return feedback.min(window(ns, local, sum(cells)))

        nominal = (power*ratio(on_ns)).upper()
        perturbed = (power*(1+delta)*feedback.min(envelope(0, local, sum(cells)))).upper()
        rise = (power*(1+delta)*heat.min(envelope(0))).upper()
        if not all(x.is_finite() for x in (nominal, perturbed, rise)):
            return dict(status="unresolved_numerical")
        row = dict(status="unresolved", occupied_ns=occupied, lost_ns=lost,
                   added_ns=added, nominal_ratio=str(nominal),
                   perturbed_ratio=str(perturbed), rise_K=str(rise), difference_K=None)
        if nominal < 1 and perturbed < 1 and rise < 20:
            # Apply nominal feedback to the profile difference. The remaining
            # drive mismatch acts on the perturbed profile.
            phase = heat.min(envelope(1).max(envelope(2)))
            amplitude = delta*heat.min(envelope(0))
            bound = (power*(phase+amplitude)/(1-nominal)).min(rise).upper()
            row.update(status="unique_bounded", difference_K=str(bound))
        return row
