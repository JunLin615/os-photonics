"""Continuous film comparison under uniform material scale errors."""
from fractions import Fraction
from .guided_ramp_arb import _drifting, _mode, _propagate


def scaled_band(max_ratio, *, radius_ppm, tied, drift_mW=5, segments=256, steps=96):
    """Both conductivities scale by χ, contact resistance by 1/χ, capacities by η.

    The factors are constant in space and time, either independently
    bounded around one or identical. The optical model is unchanged.
    """
    from flint import arb
    delta, floor = _settings(max_ratio, radius_ppm, tied, drift_mW, segments, steps)
    radius = arb(radius_ppm)/10**6
    return _cover(max_ratio, radius_ppm, tied, drift_mW, segments, steps, delta, floor,
                  1-radius, 1+radius, 1+radius)


def _cover(max_ratio, radius_ppm, tied, drift_mW, segments, steps, delta, floor,
           low_chi, high_chi, high_eta):
    from flint import arb
    gain = 1/high_chi
    speed = arb(1) if tied else low_chi/high_eta
    period = speed*arb('.0004')/(arb(max_ratio)*arb(1000).sqrt())
    arc = arb(5)/8
    dt = period*arc/steps
    end = (arb.pi()/4).cos()
    cosines = [(arb.pi()*(2*j*arc/steps-1)).cos().min(end) for j in range(steps)]
    powers = [_drifting(c, delta, "box")*gain for c in cosines]
    trial = _propagate(segments, dt, powers, *_mode()[1:], refine=True, paired=False,
                       multiple=True, coupled=True, front=True, local=True, period=period,
                       floor=floor*gain)
    advance = 1+Fraction(5*trial["step"], 8*steps)
    return dict(status=trial["status"], max_ratio=max_ratio, radius_ppm=radius_ppm, tied=tied,
                drift_mW=drift_mW, segments=segments, steps=steps, limit_s=None,
                limit_cycles=str(advance) if trial["status"] == "exit" else None,
                minimum_gain=str(gain), minimum_speed=str(speed), comparison=trial["comparison_rise_K"])


def partition(max_ratio, *, radius_ppm, pieces, segments=256, steps=96, drift_mW=5):
    """Partition only the conductivity factor. Capacity retains its full interval."""
    from flint import arb
    if type(pieces) is not int or pieces <= 0:
        raise ValueError("positive integer piece count required")
    delta, floor = _settings(max_ratio, radius_ppm, False, drift_mW, segments, steps)
    radius = Fraction(radius_ppm, 10**6)
    edges = [1-radius+2*radius*j/pieces for j in range(pieces+1)]
    endpoints = [arb(x.numerator)/x.denominator for x in edges]
    rows = [_cover(max_ratio, radius_ppm, False, drift_mW, segments, steps, delta, floor,
                   low, high, endpoints[-1]) for low, high in zip(endpoints, endpoints[1:])]
    limits = [Fraction(r["limit_cycles"]) for r in rows if r["status"] == "exit"]
    complete = len(limits) == pieces
    return dict(status="exit" if complete else "unresolved", limit_s=None,
                limit_cycles=str(max(limits)) if complete else None, blocks=rows,
                chi_edges=list(map(str, edges)), excluded=len(limits))


def _settings(max_ratio, radius_ppm, tied, drift_mW, segments, steps):
    from flint import arb
    if (not isinstance(max_ratio, str) or not arb(max_ratio).is_finite() or not arb(max_ratio) > 0
            or type(radius_ppm) is not int or not 0 <= radius_ppm < 10**6
            or type(tied) is not bool or type(drift_mW) is not int or drift_mW < 0
            or type(segments) is not int or segments <= 0 or type(steps) is not int or steps <= 0):
        raise ValueError("check frequency ceiling, scale model, power budget and grid")
    delta = arb(drift_mW)/1000
    floor = _drifting(arb(-1), delta, "box")
    if not floor > 0:
        raise ValueError("power floor must stay positive")
    return delta, floor
