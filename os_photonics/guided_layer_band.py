"""Continuous synthetic film with independent thermal layers and contact."""
from fractions import Fraction
from .guided_layer_tail import layer_modes
from .guided_ramp_arb import _depth_floor, _drifting, _lower
from .guided_scale_band import _settings
from .guided_scale_chord import _point


def layer_band(max_ratio, *, radius_ppm, drift_mW=5, segments=256, steps=96, preheat=1, phase=False,
               index_micro=None, thickness_ppm=0):
    """Exclude 300–320 K confinement conditional on an advance from the trough."""
    from flint import arb
    delta, floor = _settings(max_ratio, radius_ppm, False, drift_mW, segments, steps)
    if type(preheat) is not int or preheat < 1:
        raise ValueError("positive integer preheat subdivisions required")
    report = dict(max_ratio=max_ratio, radius_ppm=radius_ppm, drift_mW=drift_mW,
                  segments=segments, steps=steps, limit_cycles=None, limit_s=None,
                  status="unresolved")
    if preheat != 1:
        report["preheat"] = preheat
    period = arb('.0004')/(arb(max_ratio)*arb(1000).sqrt())
    arc = arb(5)/8
    dt = period*arc/steps
    end = (arb.pi()/4).cos()
    cosines = [(arb.pi()*(2*j*arc/steps-1)).cos().min(end) for j in range(steps)]
    powers = [floor]*preheat+[_drifting(c, delta, "box") for c in cosines]
    return _series(report, powers, dt, segments, radius_ppm, preheat, period/preheat,
                   phase, index_micro, thickness_ppm)


def layer_shutter(*, segments, bits, radius_ppm, phase=False, index_micro=None,
                  thickness_ppm=0, thickness_parts=1, **settings):
    """Conditional exit time for finite gate readings, with no phase assumption."""
    from flint import arb, ctx
    from .guided_gate_floor import gate_bounds
    if type(segments) is not int or segments < 1 or type(bits) is not int or bits < 64:
        raise ValueError("positive depth count and at least 64 bits required")
    if type(thickness_parts) is not int or thickness_parts < 1:
        raise ValueError("positive integer thickness_parts required")
    if thickness_parts > 1 and (type(thickness_ppm) is not int or not 0 < thickness_ppm < 10**6):
        raise ValueError("splitting requires a positive integer thickness radius below one million")
    report = gate_bounds(**settings)
    report.update(model="synthetic 532 nm film, independent thermal factors",
                  bits=bits, segments=segments, radius_ppm=radius_ppm)
    if report["status"] == "inconsistent":
        return report
    with ctx.workprec(bits):
        powers = list(map(arb, report["suffix_W"]))
        dt = arb(settings["step_s"])
        def trial(row, thickness):
            return _series(row, powers, dt, segments, radius_ppm, 0, dt,
                           phase, index_micro, thickness)
        if thickness_parts == 1:
            return trial(report, thickness_ppm)
        # Partition a single time-independent thickness error. Bounds
        # on the gate history are independent of this partition.
        from .guided_optical_phase import _Slab
        slabs = []
        for i in range(thickness_parts):
            a = Fraction((2*i-thickness_parts)*thickness_ppm, thickness_parts)
            b = a+Fraction(2*thickness_ppm, thickness_parts)
            row = trial(dict(status="unresolved", limit_s=None), _Slab(a, b))
            row["thickness_ppm"] = [str(a), str(b)]
            slabs.append(row)
        report.update(thickness_ppm=thickness_ppm, thickness_parts=thickness_parts,
                      slabs=slabs)
        if all(row["status"] == "exit" for row in slabs):
            step = max(row["step"] for row in slabs)
            report.update(status="exit", step=step, limit_s=str(step*dt))
        return report


def _series(report, powers, dt, segments, radius_ppm, preheat, warm_dt,
            phase, index_micro, thickness_ppm):
    """Each supplied floor persists through all later steps."""
    from flint import arb, ctx
    if type(phase) is not bool:
        raise ValueError("phase must be boolean")
    if index_micro is not None:
        if not phase:
            raise ValueError("index radii require optical phase correction")
        from .guided_optical_phase import index_box
        index_box(index_micro)
        report["index_micro"] = list(index_micro)
    if phase:
        report["optical"] = "first complex correction plus positive residual bound"
    steps = len(powers)-preheat
    try:
        from .guided_optical_phase import thickness_factor
        depth = thickness_factor(thickness_ppm)
        if thickness_ppm:
            report["thickness_ppm"] = thickness_ppm
        modes = layer_modes(ctx.prec, radius_ppm, thickness_ppm)
    except ArithmeticError as exc:
        return dict(report, reason=str(exc))
    radius = arb(radius_ppm)/10**6
    lo, hi = 1-radius, 1+radius
    rf = arb('101e-9')/(arb('1.5')*arb('1e-8'))
    base = 10/hi
    weights = [base+rf*depth.lower()/hi*(2*j+1)/(2*segments) for j in range(segments)]

    def residual(age, x):
        # The verified shape weights work everywhere. Re-evaluate each
        # rate at maximum support capacity and conductivity factor x.
        total = arb(0)
        for i, (_, weight) in enumerate(modes):
            v = (2*i+1)*arb.pi()/2*(1 if i%2 else arb('.997'))
            total += weight*(-v*v*x*age/(arb('1e-4')*hi)).exp()
        return total

    kernels = [[residual(j*dt, x) for j in range(1, steps+1)] for x in (lo, hi)]
    if not (kernels[0][0] <= 1 and residual(warm_dt, lo) <= 1):
        return dict(report, reason="youngest step tail may exceed one")
    previous = [arb(0)]*segments
    rises = [arb(0)]*segments
    front = arb(0)
    increments = []
    for i, power in enumerate(powers, 1):
        ramp_steps = max(i-preheat, 0)
        prior_steps = min(i, preheat)
        try:
            source = _lower(rises[0], segments, refine=True, coupled=True, local=rises,
                            phase=phase, index_micro=index_micro, thickness_ppm=thickness_ppm)
        except ArithmeticError as exc:
            return dict(report, reason=str(exc))
        current = [a.max((power*b/segments).lower()).lower() for a, b in zip(previous, source)]
        if not all(a >= b for a, b in zip(current, previous)):
            raise ArithmeticError("uncertain increment")
        change = [a-b for a, b in zip(current, previous)]
        support = 100*sum(change)
        other = sum(a*r for a, r in zip(change, weights))
        increments.append((support, other))
        previous = current
        tails, histories = [], []
        for x, kernel in zip((lo, hi), kernels):
            warm = [residual(k*warm_dt+ramp_steps*dt, x) for k in range(1, prior_steps+1)]
            ages = kernel[:ramp_steps]+warm
            histories.append(ages)
            tails.append(sum((s+x*b)*t for (s, b), t in zip(reversed(increments), ages)))
        # Bound the chord defect of -(s+x*b)*tail by e/2 times
        # the drop in b*tail. The s term alone is concave.
        drops = [a-b for a, b in zip(*histories)]
        loss = radius*sum(b*d for (_, b), d in zip(reversed(increments), drops))/2
        support_dc = 100*sum(current)
        other_dc = sum(a*r for a, r in zip(current, weights))
        endpoints = [t-x*other_dc for t, x in zip(tails, (lo, hi))]
        lower = _point(support_dc-loss, (lo, hi), endpoints)
        front = front.max(lower).lower()
        if not front.is_finite():
            raise ArithmeticError("nonfinite front")
        if front > arb('20.00001'):
            if preheat:
                cycles = Fraction(prior_steps, preheat)+Fraction(5*ramp_steps, 8*steps)
                report.update(status="exit", limit_cycles=str(cycles))
            else:
                report.update(status="exit", step=i, limit_s=str(i*dt))
            break
        # At depth z subtract the largest possible front-to-z DC drop.
        static = _depth_floor(current, arb(0), arb(0), rf*depth.upper()/lo)
        moment = sum(a*(2*i+1) for i, a in enumerate(current))*rf*depth.upper()/(2*segments*lo)
        rises = [old.max(front-moment+d).min(20).lower() for old, d in zip(rises, static)]
    return dict(report, comparison_rise_K=str(front))
