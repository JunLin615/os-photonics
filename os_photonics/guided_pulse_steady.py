"""Exclude or certify all-time in-range solutions under constant illumination."""
from .guided_illuminated import _gains
from .guided_ramp_arb import _lower


def envelope(*, peak_mW, steps=24, segments=64, bits=96):
    """Bound a whole-line solution. No initial data or free heat is allowed."""
    from flint import arb, ctx
    if (type(peak_mW) is not int or peak_mW < 0 or type(bits) is not int or bits < 64
            or any(type(x) is not int or x < 1 for x in (steps, segments))):
        raise ValueError("check integer power, steps, cells and precision")
    with ctx.workprec(bits):
        history = []
        power = arb(peak_mW)/1000
        floor_mK = 0
        for _ in range(steps):
            floor = arb(floor_mK)/1000
            try:
                profile = _lower(floor, segments, refine=True, coupled=True,
                                 local=[floor]*segments, phase=True,
                                 index_micro=(100, 100), thickness_ppm=5000)
            except ArithmeticError:
                return dict(status="unresolved_optical", history=history)
            rear = power*sum(profile)*110/(segments*arb("1.005"))
            film = arb(101)*arb(".995")/(15*arb("1.005"))
            front = rear+power*film*sum(j*x for j, x in enumerate(profile))/segments**2
            if not (rear.is_finite() and front.is_finite()):
                return dict(status="unresolved_numerical", history=history)
            history.append(dict(floor_mK=floor_mK, rear_K=str(rear.lower()),
                                front_K=str(front.lower())))
            if front > 20:
                return dict(status="excluded_in_range", history=history)
            updated = int((rear*1000).lower().floor().unique_fmpz())
            if updated <= floor_mK:
                break
            floor_mK = updated
        gains = _gains(segments, bits, 20, floor_mK)
        if gains is None:
            return dict(status="unresolved_optical", history=history)
        rise, ratio = (power*x for x in gains[:2])
        status = "unique_steady" if rise < 20 and ratio < 1 else "unresolved"
        return dict(status=status, history=history, floor_mK=floor_mK,
                    rise_K=str(rise.upper()), ratio=str(ratio.upper()))
