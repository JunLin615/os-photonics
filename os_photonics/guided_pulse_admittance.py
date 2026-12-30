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


def worst(*, resistance_K_W, capacity_nJ_K, peak_mW, window_ns, on_ns,
          lag_ns, modes=512, bits=96):
    """Attainable surface maxima under a sliding full-power time limit.

    Assume bounded histories on the whole real axis, with no free initial
    temperature. Both the energy window and the lag may include their edges.
    """
    from flint import arb, ctx
    if (type(window_ns) is not int or type(lag_ns) is not int
            or not 0 <= lag_ns <= window_ns):
        raise ValueError("require integer lag in the sliding window")
    maximum = surface(resistance_K_W=resistance_K_W, capacity_nJ_K=capacity_nJ_K,
                      peak_mW=peak_mW, period_ns=window_ns, on_ns=on_ns,
                      after_ns=0, modes=modes, bits=bits)
    if maximum["status"] != "bounded":
        return maximum
    duration = min(lag_ns, on_ns)
    with ctx.workprec(bits):
        warm = cool = arb(0)
        if duration and peak_mW:
            dc = arb(resistance_K_W)*peak_mW/1000
            scale = resistance_K_W*capacity_nJ_K
            roots = _units(modes, bits)
            step_defect, cooling_defect = arb(0), arb(0)
            for square in roots[:-1]:
                rate = square/scale
                step_defect += 2*(-rate*duration).exp()/square
                fraction = ((-rate*on_ns).expm1()*(-rate*lag_ns).expm1()
                            / (-(-rate*window_ns).expm1()))
                cooling_defect += 2*(1-fraction)/square
            tail = (dc*(-roots[-1]*duration/scale).exp()).upper()
            warm = dc*(1-step_defect)+arb(0, tail)
            cool = dc*(1-cooling_defect)+arb(0, 2*tail)
        if not (warm.is_finite() and cool.is_finite()):
            return dict(status="unresolved_numerical")
        return dict(status="bounded", peak_K=maximum["rise_K"],
                    warming_K=warm.str(more=True), cooling_K=cool.str(more=True),
                    absolute_K=warm.str(more=True), latest_ns=duration)
