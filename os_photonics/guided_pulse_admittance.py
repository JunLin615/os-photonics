"""Surface rise after rectangular heat pulses on an isolated support."""
from functools import lru_cache


@lru_cache(maxsize=8)
def _units(modes, bits):
    from flint import arb
    return tuple((arb.pi()*(2*j+1)/2)**2 for j in range(modes+1))


def surface(*, resistance_K_W, capacity_nJ_K, peak_mW, period_ns, on_ns,
            after_ns, modes=512, bits=96):
    """Enclose periodic surface temperature rise during the dark gap.

    Use a prescribed front heat current and fixed rear temperature.
    No film, interface resistance or optical feedback is included.
    """
    from flint import arb, ctx
    positive = (resistance_K_W, capacity_nJ_K, period_ns, modes, bits)
    if (any(type(x) is not int or x <= 0 for x in positive) or bits < 64
            or any(type(x) is not int or x < 0 for x in (peak_mW, on_ns, after_ns))
            or on_ns+after_ns > period_ns):
        raise ValueError("check integer thermal, power, pulse, dark time and precision data")
    with ctx.workprec(bits):
        dc = arb(resistance_K_W)*peak_mW/1000
        scale_ns = resistance_K_W*capacity_nJ_K
        if on_ns in (0, period_ns) or not peak_mW:
            return dict(status="bounded", rise_K=str(dc if on_ns else arb(0)), tail_K="0")
        roots = _units(modes, bits)
        bulk = arb(0)
        for square in roots[:-1]:
            rate = square/scale_ns
            denominator = -(-rate*period_ns).expm1()
            if after_ns:
                term = (-rate*after_ns).exp()*(-(-rate*on_ns).expm1())
            else:
                term = (-rate*on_ns).exp()*(-(-rate*(period_ns-on_ns)).expm1())
            bulk += 2*term/(square*denominator)
        tail = (dc*(-roots[-1]*(after_ns or on_ns)/scale_ns).exp()).upper()
        total = dc*(bulk if after_ns else 1-bulk)+arb(0, tail)
        if not total.is_finite():
            return dict(status="unresolved_numerical")
        return dict(status="bounded", rise_K=total.str(more=True), tail_K=str(tail))
