"""Rectangular pulse trains in the synthetic 13AC film model."""
from .guided_burst import _impulse, _windows
from .guided_illuminated import _gains
from .guided_shift import _kernel


def cycle(*, period_ns, on_ns, peak_mW, lag_ns, rate_per_s, target_uK,
          segments=64, bits=96):
    """Certify a periodic orbit, phase sensitivity and startup from the bath.

    lag_ns is an integer shift modulo period_ns. The target applies to the
    unshifted startup error at every instant from sufficient_cycles onward.
    """
    from flint import arb, ctx
    positive = (period_ns, rate_per_s, target_uK, segments, bits)
    if (any(type(x) is not int or x <= 0 for x in positive)
            or type(on_ns) is not int or not 0 <= on_ns <= period_ns
            or type(lag_ns) is not int or type(peak_mW) is not int or peak_mW < 0
            or bits < 64):
        raise ValueError("check integer pulse, power, lag, rate, target, cells and precision")
    lag = lag_ns % period_ns
    unmatched = min(lag, period_ns-lag, on_ns, period_ns-on_ns)
    with ctx.workprec(bits):
        impulse, gains = _impulse(bits), _gains(segments, bits)
        if impulse is None or gains is None:
            return dict(status="unresolved")
        heat, feedback, _, local, cells, total, peak = gains
        power = arb(peak_mW)/1000
        period = arb(period_ns)/10**9
        args = impulse, arb(on_ns)/10**9, period

        def rise_bound(ns):
            driven = _windows(peak, total, impulse, arb(ns)/10**9, period, 0)
            return (power*heat.min(driven)).upper()

        rise = rise_bound(on_ns)
        ratio = (power*feedback.min(_windows(local, sum(cells), *args, 0))).upper()
        if not (rise.is_finite() and ratio.is_finite()):
            return dict(status="unresolved_numerical")
        row = dict(status="unresolved", rise_K=str(rise), ratio=str(ratio),
                   unmatched_ns=unmatched, phase_K=None, sufficient_cycles=None)
        if not (rise < 20 and ratio < 1):
            return row
        # Nonnegative source responses of the two unmatched pulse pieces
        # subtract. Their absolute difference costs at most one majorant.
        phase = rise.min(rise_bound(unmatched)/(1-ratio)).upper()
        row.update(status="unique_periodic", phase_K=str(phase))
        target = arb(target_uK)/10**6
        if rise <= target:
            row["sufficient_cycles"] = 0
            return row
        if rate_per_s >= 22000:
            return row
        kernel = _kernel(rate_per_s, bits)
        if kernel is None:
            return row
        factor, base, slope = kernel
        gain = sum((base+slope*j/segments)*a for j, a in enumerate(cells, 1))
        q = (power*gain.min(_windows(local, sum(cells), *args, rate_per_s))).upper()
        row["shifted_ratio"] = str(q)
        if q < 1:
            prefactor = (factor*rise/(1-q)).upper()
            count = (prefactor/target).log()/(rate_per_s*period)
            if count.is_finite():
                row.update(startup_K=str(prefactor),
                           sufficient_cycles=max(0, int(count.upper().ceil().unique_fmpz())))
        return row
