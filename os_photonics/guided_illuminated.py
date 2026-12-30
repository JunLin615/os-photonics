"""Contraction under a common bounded drive on the 13AC synthetic film."""
from functools import lru_cache

from .guided_ramp_arb import _edges, _envelope, _kernel


@lru_cache(maxsize=8)
def _gains(segments, bits, ceiling_K=20, floor_mK=0):
    """Steady front gains for nonnegative absorption and source differences."""
    from flint import acb, arb
    from .guided_optical_phase import thickness_factor

    depth = thickness_factor(5000)
    b = 2*arb.pi()*101/532*depth
    n, slope = acb("2.07", ".12"), acb("-.003", ".004")
    floor = arb(floor_mK)/1000
    if ceiling_K != 20 or floor_mK:
        n = acb("2.1", ".08")+slope*(ceiling_K+floor)/2
    dn = (ceiling_K-floor)/2*abs(slope)+arb(2).sqrt()/10000
    change = dn*(2*abs(n)+dn)
    prime = 2*(abs(n)+dn)*abs(slope)
    loss = 2*arb("2.1001")*arb(".1601")
    if ceiling_K != 20:
        loss = 2*arb("2.1001")*(arb(".0801")+arb(".004")*ceiling_K)
    loss_prime = abs((2*n*slope).imag)+2*dn*abs(slope)
    rear = arb("1.52")
    wave = b*n
    det = (wave*wave.sin()+acb(0, 1)*b*(rear+1)*wave.cos()
           +b*rear*wave.sin()/n)
    if not abs(det) > 0:
        return None

    def edges(a):
        return [x for _, x in _edges(n, wave, a, segments, _envelope(n, wave, a))]
    left, right = edges(1)[::-1], edges(rear)
    coef = (b*b/(segments*abs(det))).upper()

    def apply(source):
        return [(coef*x).upper() for x in _kernel(left, right, source)]

    ratio = (change*max(apply([arb(1)]*segments))).upper()
    if not ratio < 1:
        return None

    def solve(base):
        values = [(max(base)/(1-ratio)).upper()]*segments
        for _ in range(6):
            values = [(a+change*x).upper() for a, x in zip(base, apply(values))]
        return values

    field = solve([(2*b*x/abs(det)).upper() for x in right])
    derivative = solve([(prime*x).upper() for x in apply(field)])
    scale = arb(1, arb(5)/1000)
    rf, cf = depth*101/(15*scale), depth*arb("1.717e-9")*scale
    rs, cs, rc = 100/scale, arb("1e-6")*scale, 10/scale
    memory = cf*(rf/2+rc+rs)+cs*rs/2
    heat, feedback, local = arb(0), arb(0), arb(0)
    cells = []
    total, peak = arb(0), arb(0)
    for j, (f, q) in enumerate(zip(field, derivative)):
        # Rear-first normalized cells, largest resistance at front edge.
        weight = b*(rs+rc+rf*(j+1)/segments)/segments
        heat += weight*loss*f*f
        total += b*loss*f*f/segments
        peak = max(peak, (b*loss*f*f/cf).upper())
        sensitivity = loss_prime*f*f+2*loss*f*q
        feedback += weight*sensitivity
        cells.append((b*sensitivity/segments).upper())
        local = max(local, (b*sensitivity/cf).upper())
    return heat.upper(), feedback.upper(), memory.upper(), local, tuple(cells), total.upper(), peak


def recovery(*, initial_mK, peak_mW, rate_per_s, segments=64, bits=96):
    """Compare two histories of the same drive, with initial rises in [0, initial_mK]."""
    from flint import arb, ctx
    values = (initial_mK, peak_mW, rate_per_s, segments, bits)
    if (any(type(x) is not int or x < 0 for x in values)
            or initial_mK > 20000 or not rate_per_s or not segments or bits < 64):
        raise ValueError("check integer initial rise, peak power, positive rate, cells and precision")
    with ctx.workprec(bits):
        gains = _gains(segments, bits)
        if gains is None:
            return dict(status="unresolved_optical")
        heat, feedback, memory = gains[:3]
        power = arb(peak_mW)/1000
        rise = arb(initial_mK)/1000+power*heat
        ratio = power*feedback+rate_per_s*memory
        if not (rise.is_finite() and ratio.is_finite()):
            return dict(status="unresolved_numerical")
        in_box = bool(rise < 20)
        contracts = bool(ratio < 1)
        status = "decay" if in_box and contracts else "unresolved"
        return dict(status=status, in_box=in_box, conditional_decay=contracts,
                    comparison_rise_K=str(rise.upper()), shifted_ratio=str(ratio.upper()),
                    heat_K_W=str(heat), feedback_per_W=str(feedback), memory_s=str(memory),
                    multiplier=str((1/(1-ratio)).upper()) if status == "decay" else None)


def existence(*, initial_mK, peak_mW, rate_per_s, segments=64, bits=96):
    """Sufficient global mild-solution and separate common-drive decay tests.

    See docs/guided_modulation.md for initial, material and waveform regularity.
    A missing Picard step means arbitrary duration for a zero source or a
    sub-nanosecond rounding limit for a nonzero source.
    """
    from flint import arb, ctx
    result = recovery(initial_mK=initial_mK, peak_mW=peak_mW, rate_per_s=rate_per_s,
                      segments=segments, bits=bits)
    if "in_box" not in result:
        return dict(status=result["status"], recovery=result)
    with ctx.workprec(bits):
        local = _gains(segments, bits)[3]
        lipschitz = (local*peak_mW/1000).upper()
        if not lipschitz.is_finite():
            return dict(status="unresolved_numerical", recovery=result)
        step = None
        if lipschitz > 0:
            ns = int((arb(500000000)/lipschitz).lower().floor().unique_fmpz())
            step = ns or None
        return dict(status="unique_mild" if result["in_box"] else "unresolved",
                    local_per_W_s=str(local), lipschitz_per_s=str(lipschitz),
                    half_step_ns=step, recovery=result)
