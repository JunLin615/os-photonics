"""Continuous film comparison under uniform material scale errors."""
from fractions import Fraction
from .guided_ramp_arb import _drifting, _mode, _propagate


def scaled_band(max_ratio, *, radius_ppm, tied, drift_mW=5, segments=256, steps=96):
    """Both conductivities scale by χ, contact resistance by 1/χ, capacities by η.

    The factors are constant in space and time, either independently
    bounded around one or identical. The optical model is unchanged.
    """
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
    radius = arb(radius_ppm)/10**6
    gain = 1/(1+radius)
    speed = arb(1) if tied else (1-radius)/(1+radius)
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
