"""Sliding-window upper bounds for the 13AC illuminated film."""
from .guided_illuminated import _gains
from .guided_shift import _kernel, recovery as peak_recovery


def _impulse(bits):
    """Two exponential upper estimates for heat impulses confined to film."""
    from flint import arb
    from .guided_optical_phase import thickness_factor
    if _kernel(24000, bits) is None or _kernel(22000, bits) is None:
        return None
    _, base, slope = _kernel(22000, bits)
    depth = thickness_factor(5000)
    scale = arb(1, arb(5)/1000)
    rf, cf = depth*101/(15*scale), depth*arb("1.717e-9")*scale
    u = (24000*rf*cf).sqrt()
    return (1/u.cos()).upper(), ((base+slope)/arb(1).exp()).upper()


def _windows(local, total, impulse, on, window, rate):
    """Recent window by maximum source rate, then older windows by energy."""
    from flint import arb
    direct, energy = impulse
    a, b = 24000-rate, 22000-rate
    first = direct*local*(-(-a*on).expm1())/a
    tail = -energy*total*(on/window)*(-(-b*window).expm1()).log()
    return first+tail


def recovery(*, initial_mK, peak_mW, rate_per_s, on_ns, window_ns,
             segments=64, bits=96):
    """Bound arbitrary shared drives with sliding full-power time <= on_ns."""
    from flint import arb, ctx
    if (type(on_ns) is not int or type(window_ns) is not int
            or not 0 <= on_ns <= window_ns or window_ns == 0):
        raise ValueError("require integer 0 <= on_ns <= positive window_ns")
    prior = peak_recovery(initial_mK=initial_mK, peak_mW=peak_mW,
                          rate_per_s=rate_per_s, segments=segments, bits=bits)
    if "base_K_W" not in prior or rate_per_s >= 22000:
        return dict(status="unresolved", peak_only=prior)
    with ctx.workprec(bits):
        impulse = _impulse(bits)
        if impulse is None:
            return dict(status="unresolved", peak_only=prior)
        heat, _, _, local, cells, total, peak = _gains(segments, bits)
        factor, base, slope = _kernel(rate_per_s, bits)
        gain = sum((base+slope*j/segments)*a for j, a in enumerate(cells, 1))
        args = impulse, arb(on_ns)/10**9, arb(window_ns)/10**9
        power = arb(peak_mW)/1000
        rise = arb(initial_mK)/1000 + power*heat.min(_windows(peak, total, *args, 0))
        ratio = power*gain.min(_windows(local, sum(cells), *args, rate_per_s))
        if not (rise.is_finite() and ratio.is_finite()):
            return dict(status="unresolved_numerical", peak_only=prior)
        unique, contracts = bool(rise < 20), bool(ratio < 1)
        decay = unique and contracts
        return dict(status="decay" if decay else "unresolved", peak_only=prior,
                    unique_mild=unique, conditional_decay=contracts,
                    comparison_rise_K=str(rise.upper()), shifted_ratio=str(ratio.upper()),
                    multiplier=str((factor/(1-ratio)).upper()) if decay else None)
