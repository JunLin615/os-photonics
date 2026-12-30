"""Continuous synthetic film with independent thermal layers and contact."""
from fractions import Fraction
from .guided_layer_tail import layer_modes
from .guided_ramp_arb import _depth_floor, _drifting, _lower
from .guided_scale_band import _settings
from .guided_scale_chord import _point



def layer_band(max_ratio, *, radius_ppm, drift_mW=5, segments=256, steps=96):
    """Exclude 300–320 K confinement conditional on an advance from the trough."""
    from flint import arb, ctx
    delta, floor = _settings(max_ratio, radius_ppm, False, drift_mW, segments, steps)
    report = dict(max_ratio=max_ratio, radius_ppm=radius_ppm, drift_mW=drift_mW,
                  segments=segments, steps=steps, limit_cycles=None, limit_s=None,
                  status="unresolved")
    try:
        modes = layer_modes(ctx.prec, radius_ppm)
    except ArithmeticError as exc:
        return dict(report, reason=str(exc))
    radius = arb(radius_ppm)/10**6
    lo, hi = 1-radius, 1+radius
    period = arb('.0004')/(arb(max_ratio)*arb(1000).sqrt())
    arc = arb(5)/8
    dt = period*arc/steps
    end = (arb.pi()/4).cos()
    cosines = [(arb.pi()*(2*j*arc/steps-1)).cos().min(end) for j in range(steps)]
    powers = [floor]+[_drifting(c, delta, "box") for c in cosines]
    rf = arb('101e-9')/(arb('1.5')*arb('1e-8'))
    base = 10/hi
    weights = [base+rf/hi*(2*j+1)/(2*segments) for j in range(segments)]

    def residual(age, x):
        # The verified shape weights work everywhere. Re-evaluate each
        # rate at maximum support capacity and conductivity factor x.
        total = arb(0)
        for i, (_, weight) in enumerate(modes):
            v = (2*i+1)*arb.pi()/2*(1 if i%2 else arb('.997'))
            total += weight*(-v*v*x*age/(arb('1e-4')*hi)).exp()
        return total

    kernels = [[residual(j*dt, x) for j in range(1, steps+1)] for x in (lo, hi)]
    if not kernels[0][0] <= 1:
        return dict(report, reason="youngest step tail may exceed one")
    previous = [arb(0)]*segments
    rises = [arb(0)]*segments
    front = arb(0)
    increments = []
    for j, power in enumerate(powers):
        source = _lower(rises[0], segments, refine=True, coupled=True, local=rises)
        current = [a.max((power*b/segments).lower()).lower() for a, b in zip(previous, source)]
        if not all(a >= b for a, b in zip(current, previous)):
            raise ArithmeticError("uncertain increment")
        change = [a-b for a, b in zip(current, previous)]
        support = 100*sum(change)
        other = sum(a*r for a, r in zip(change, weights))
        increments.append((support, other))
        previous = current
        tails = []
        for x, kernel in zip((lo, hi), kernels):
            warm = residual(period+j*dt, x)
            ages = [*kernel[:j], warm]
            tails.append(sum((s+x*b)*t for (s, b), t in zip(reversed(increments), ages)))
        # Bound the chord defect of -(s+x*b)*tail by e/2 times
        # the drop in b*tail. The s term alone is concave.
        drops = [a-b for a, b in zip(*[k[:j] for k in kernels])]
        drops.append(residual(period+j*dt, lo)-residual(period+j*dt, hi))
        loss = radius*sum(b*d for (_, b), d in zip(reversed(increments), drops))/2
        support_dc = 100*sum(current)
        other_dc = sum(a*r for a, r in zip(current, weights))
        endpoints = [t-x*other_dc for t, x in zip(tails, (lo, hi))]
        lower = _point(support_dc-loss, (lo, hi), endpoints)
        front = front.max(lower).lower()
        if not front.is_finite():
            raise ArithmeticError("nonfinite front")
        if front > arb('20.00001'):
            report.update(status="exit", limit_cycles=str(1+Fraction(5*j, 8*steps)))
            break
        # At depth z subtract the largest possible front-to-z DC drop.
        static = _depth_floor(current, arb(0), arb(0), rf/lo)
        moment = sum(a*(2*i+1) for i, a in enumerate(current))*rf/(2*segments*lo)
        rises = [old.max(front-moment+d).min(20).lower() for old, d in zip(rises, static)]
    return dict(report, comparison_rise_K=str(front))
