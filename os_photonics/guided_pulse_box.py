"""Temperature-restricted periodic heat map tests for the 13AC column."""
from .guided_burst import _windows, _impulse
from .guided_illuminated import _gains
from .guided_pulse_contact import _history


def test_box(*, peak_mW, on_ns, period_ns, ceiling_K, iterations=8,
             segments=64, bits=96, modes=512):
    """Test a single rise ceiling. Uniqueness refers to this box only."""
    from flint import arb, ctx
    positive = (period_ns, ceiling_K, iterations, segments, bits, modes)
    if (any(type(x) is not int or x <= 0 for x in positive)
            or type(peak_mW) is not int or peak_mW < 0
            or type(on_ns) is not int or not 0 <= on_ns <= period_ns
            or ceiling_K > 20 or bits < 64):
        raise ValueError("check integer power, pulse, ceiling, counts and precision")
    with ctx.workprec(bits):
        gains = _gains(segments, bits, ceiling_K)
        impulse = _impulse(bits)
        if gains is None or impulse is None:
            return dict(status="unresolved")
        heat, feedback, _, local, cells, total, peak = gains

        def response(static, maximum, mass):
            gain = _windows(maximum, mass, impulse, arb(on_ns)/10**9, arb(period_ns)/10**9, 0)
            bound = (peak_mW*static.min(gain)/1000).upper()
            if not bound.is_finite():
                return None
            series = _history(bound, peak_mW*mass/1000, on_ns, period_ns,
                              iterations, modes, bits)
            return arb(series[-1]["stack_K"]).upper() if series else None

        rise = response(heat, peak, total)
        ratio = response(feedback, local, sum(cells))
        if rise is None or ratio is None:
            return dict(status="unresolved")
        unique = rise < ceiling_K and ratio < 1
        return dict(status="unique_in_box" if unique else "unresolved",
                    ceiling_K=ceiling_K, rise_K=str(rise), ratio=str(ratio))
