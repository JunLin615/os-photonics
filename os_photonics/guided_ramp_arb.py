"""Arb comparison for the 532 nm synthetic continuous-film input only."""


def _envelope(index, wave, exterior):
    ratio = exterior/index
    return ((abs(1-ratio)+abs(1+ratio))/2*wave.imag.exp()).upper()


def _edges(index, wave, exterior, n, bound):
    """Bounds on the fundamental solution from one surface inward."""
    from flint import acb, arb
    h = arb(1)/(2*n)
    radius = (abs(wave)*h)**2*bound/2
    ratio = acb(0, 1)*exterior/index
    for j in range(n):
        z = wave*((2*j+1)*h)
        c, s = z.cos(), z.sin()
        v, d = c-ratio*s, -wave*(s+ratio*c)
        a = abs(v)**2
        shift = 2*h*abs((v.conjugate()*d).real)
        low = ((a-shift).max(0).sqrt()-radius).max(0)
        high = (a+shift+(abs(d)*h)**2).sqrt()+radius
        yield low.lower(), high.upper()


def _kernel(left, right, values):
    """Apply right[min(i,j)] left[max(i,j)] to a nonnegative input."""
    from flint import arb
    previous = arb(0)
    out = []
    for l, r, x in zip(left, right, values):
        previous += r*x
        out.append(l*previous)
    following = arb(0)
    for i in reversed(range(len(values))):
        out[i] = (out[i]+right[i]*following).upper()
        following += left[i]*values[i]
    return out


def _depth_floor(current, tail, base, rf):
    """DC at rearward edges less a common transient bound on the entire film."""
    from flint import arb
    n = len(current)
    remaining = sum(current)
    moment = arb(0)
    total = base*remaining
    for j, power in enumerate(current):
        yield (total+rf*(moment+remaining*j/n)-tail).lower()
        remaining -= power
        moment += power*(2*j+1)/(2*n)


def _lower(rise, n, *, refine=False, coupled=False, local=None, phase=False, index_micro=None,
           thickness_ppm=0):
    """Pointwise fractional absorption per unit normalized depth in each cell."""
    from flint import acb, arb
    from .guided_optical_phase import thickness_factor
    b = 2*arb.pi()*101/532*thickness_factor(thickness_ppm)
    slope = acb('-.003', '.004')
    index = acb('2.1', '.08')+slope*((rise+20)/2)
    delta = abs(slope)*((20-rise)/2)
    offset = None
    if index_micro is not None:
        if not (phase and refine and coupled and local is not None):
            raise ValueError("index radii require local phase correction")
        from .guided_optical_phase import index_box
        real, loss, offset = index_box(index_micro)
        if offset is not None:
            delta += abs(offset).upper()
    wave = b*index
    rear = arb('1.52')

    def value(z):
        return (wave*z).cos()-acb(0, 1)*(rear/index)*(wave*z).sin()

    derivative = -wave*wave.sin()-acb(0, 1)*b*rear*wave.cos()
    det = acb(0, 1)*b*value(1)-derivative
    wronskian = abs(det)
    left = _envelope(index, wave, 1)
    right = _envelope(index, wave, rear)
    norm = b*b*left*right*delta*(2*abs(index)+delta)/wronskian
    if not norm < 1:
        raise ArithmeticError("inverse not established")
    defect = right*(norm/(1-norm)+abs(wave)/(2*n))
    # With a uniform lower rise, n_real >= 2.04 and k >= .08+.004*rise.
    k = arb('.08')+arb('.004')*rise
    factor = b*2*arb('2.04')*k*(2*b/wronskian)**2
    if coupled:
        # The loss polynomial is concave over the entire interval.
        product = ((arb('2.1')-arb('.003')*rise)*k).min(arb('2.04')*arb('.16'))
        factor = b*2*product*(2*b/wronskian)**2
    if refine:
        lower, r = zip(*_edges(index, wave, rear, n, right))
        l = [a for _, a in _edges(index, wave, 1, n, left)][::-1]
        coeff = (norm/(left*right*n)).upper()
        error = [(right*norm/(1-norm)).upper()]*n
        for _ in range(4):
            response = _kernel(l, r, [a+e for a, e in zip(r, error)])
            error = [old.min(coeff*x).upper() for old, x in zip(error, response)]
        if local is not None:
            scale = b*2*(2*b/wronskian)**2
            def absorption(t):
                if offset is not None:
                    def product(x):
                        return ((arb("2.1")-arb(".003")*x-real)
                                *(arb(".08")+arb(".004")*x-loss))
                    return scale*product(t).min(product(20))
                value = (arb("2.1")-arb(".003")*t)*(arb(".08")+arb(".004")*t)
                return scale*value.min(arb("2.04")*arb(".16"))
            floors = [(a-e).max(0)**2 for a, e in zip(lower, error)]
            if phase:
                from .guided_optical_phase import intensity
                second = [(coeff*q).upper() for q in _kernel(l, r, error)]
                correction = intensity(b, index, wave, rear, det, slope, rise,
                                       local, lower, r, second, offset)
                floors = [a.max(bounded) for a, bounded in zip(floors, correction)]
            return [(absorption(t)*f).lower() for t, f in zip(local, floors)]
        return [(factor*(a-e).max(0)**2).lower() for a, e in zip(lower, error)]
    return [(factor*(abs(value(arb(2*j+1)/(2*n)))-defect).max(0)**2).lower() for j in range(n)]


def _mode():
    from flint import arb
    # Thermal resistance and capacity of film, support and contact.
    rf = arb('101e-9')/(arb('1.5')*arb('1e-8'))
    cf = arb('101e-9')*arb('1e-8')*1700000
    rs, cs, rc = arb(100), arb('1e-6'), arb(10)
    tau = cf*(rf/2+rc+rs)+cs*rs/2
    rate = arb('1.2')/tau
    u, v = (rate*rf*cf).sqrt(), (rate*rs*cs).sqrt()
    flux = u*u.sin()/rf
    top = u.cos()-rc*flux
    rear = top*v.cos()-flux*rs*v.sin()/v
    if not (u > 0 and v > 0 and u < arb.pi()/2 and v < arb.pi()/2 and top > 0 and rear > 0):
        raise ArithmeticError("invalid mode")
    return tau, rate, rs+rc, (rs+rc+rf)/top


def _pair():
    """Admissible front weights for a two-term heat supersolution."""
    from flint import arb
    tau, rate, _, _ = _mode()
    rf = arb('101e-9')/(arb('1.5')*arb('1e-8'))
    cf = arb('101e-9')*arb('1e-8')*1700000
    second = arb('11.2')/tau

    def layer(r):
        u = (r*rf*cf).sqrt()
        v = (r*arb('1e-4')).sqrt()
        flux = u*u.sin()/rf
        top = u.cos()-10*flux
        if not (u > 0 and u < arb.pi()/2 and top > 0):
            return None

        def support(x):
            return top*(v*x).cos()-flux*100*(v*x).sin()/v

        if not support(1) > 0:
            return None
        return u.cos(), [support(arb(2*j+1, 1)/512) for j in range(256)]

    slow, fast = layer(rate), layer(second)
    if slow is None or fast is None:
        return []
    result = []
    for i in range(80, 101, 5):
        a, b = arb(i)/100, arb(101-i)/100
        if not a*slow[0]+b*fast[0] >= 1:
            continue
        if all(a*u+b*v >= 1-arb(j)/256 for j, (u, v) in enumerate(zip(slow[1], fast[1]))):
            result.append((i, a, b, second))
    return result


def _drifting(c, delta, shape):
    """Minimum over cosines from c through one and either sine sign."""
    from flint import arb
    mean, peak = arb('.6'), arb('.36')
    if shape == "mean_cosine":
        return mean+peak*c-delta*(1+abs(c))
    if shape == "ball":
        return mean+peak*c-delta*arb(2).sqrt()
    if shape != "box":
        raise ValueError("unknown drift shape")
    # On the negative-cosine half the sine allowance can move
    # the minimum away from the trough. On the other half the
    # remaining slope is positive since delta < peak.
    scale = peak+delta
    critical = -scale/(scale**2+delta**2).sqrt()
    x = c.max(critical)
    return mean+peak*x-delta*(1+abs(x)+(1-x*x).max(0).sqrt())


def check(n, ratio=None, stop=0, *, refine=False, paired=False, multiple=False, preheat=False,
          coupled=False, steps=24, front=False, drift_mW=0, drift_shape="mean_cosine", local=False):
    """Equal steps from trough through stop/16 cycles after crest, or a constant floor."""
    from flint import arb
    if type(drift_mW) is not int or not 0 <= drift_mW < 120 or (drift_mW and ratio is None):
        raise ValueError("use integer drive errors from 0 to 119 mW on a periodic reference")
    if drift_shape not in ("mean_cosine", "ball", "box"):
        raise ValueError("unknown drift shape")
    delta = arb(drift_mW)/1000
    floor = arb(".24")-2*delta if drift_shape == "mean_cosine" else _drifting(arb(-1), delta, drift_shape)
    if not floor > 0:
        raise ValueError("drift must preserve positive power")
    if type(local) is not bool or (local and not (front and coupled)):
        raise ValueError("local bounds require front and coupled checks")
    if type(front) is not bool or (front and not refine):
        raise ValueError("front bound requires refinement")
    if type(steps) is not int or steps <= 0 or type(coupled) is not bool:
        raise ValueError("use positive integer steps and a boolean coupled flag")
    if type(multiple) is not bool or (multiple and not refine):
        raise ValueError("multiple modes require refinement")
    if type(preheat) is not bool or (preheat and (not multiple or ratio is None)):
        raise ValueError("preheat requires multiple modes and a periodic drive")
    if type(paired) is not bool or (paired and not refine):
        raise ValueError("paired requires refinement")
    if type(refine) is not bool:
        raise ValueError("refine must be boolean")
    if type(n) is not int or n <= 0 or type(stop) is not int or not 0 <= stop <= 4:
        raise ValueError("check segment count and stop index")
    tau, rate, base, peak = _mode()
    if ratio is None:
        dt = tau/4
        powers = [arb('.8')]*steps
    else:
        if not arb(ratio).is_finite() or not arb(ratio) > 0:
            raise ValueError("positive frequency ratio required")
        period = arb('.0004')/(arb(ratio)*arb(1000).sqrt())
        length = arb(8+stop)/16
        dt = length*period/steps
        end = (arb.pi()*stop/8).cos()
        cosines = [(arb.pi()*(2*j*length/steps-1)).cos().min(end) for j in range(steps)]
        powers = [_drifting(c, delta, drift_shape) for c in cosines]
    return _propagate(n, dt, powers, rate, base, peak, refine=refine, paired=paired,
                      multiple=multiple, coupled=coupled, front=front,
                      period=period if preheat else None, floor=floor, local=local)


def _propagate(n, dt, powers, rate, base, peak, *, refine, paired, multiple, coupled,
               front, period=None, floor=None, local=False):
    """Each power floor must persist from its step through the remaining horizon."""
    from flint import arb
    preheat = period is not None
    steps = len(powers)
    kernel = [(base-peak*(-rate*dt*j).exp()).max(0).lower() for j in range(1, steps+1)]
    if refine:
        rf = arb('101e-9')/(arb('1.5')*arb('1e-8'))
        factors = [(base+rf*(2*j+1)/(2*n))/(base+rf) for j in range(n)]
        tails = [peak*(-rate*dt*j).exp() for j in range(1, steps+1)]
        if paired:
            modes = _pair()
            if modes:
                # Both front coefficients sum to 1.01. The smallest
                # admissible slow coefficient minimizes every positive lag.
                _, a, b, second = modes[0]
                for j in range(1, steps+1):
                    value = (base+rf)*(a*(-rate*dt*j).exp()+b*(-second*dt*j).exp())
                    tails[j-1] = tails[j-1].min(value)
        if multiple:
            from .guided_tail_modes import tail
            for k in range(steps):
                tails[k] = tails[k].min((base+rf)*tail(dt*(k+1)))
        weighted = []
        front_dc = []
        front_rise = arb(0)
    previous = [arb(0)]*n
    increments = []
    rise = arb(0)
    if preheat:
        # This source is present for a full period before the trough
        # and guaranteed to remain present through the complete ramp.
        previous = [(floor*x/n).lower() for x in _lower(rise, n, refine=True, coupled=coupled)]
        warm_power = sum(previous).lower()
        warm_dc = (base+rf)*sum(a*f for a, f in zip(previous, factors))
        warm_peak = warm_dc.upper()
        warm = [(base*warm_power-warm_peak*tail(period+j*dt)).max(0).lower() for j in range(steps+1)]
        rise = warm[0]
        if not 0 <= rise < 20:
            raise ArithmeticError("invalid preheat comparison")
    temperatures = [rise]*n if local else None
    for j, power in enumerate(powers):
        q = _lower(rise, n, refine=refine, coupled=coupled, local=temperatures)
        current = [old.max((power*x/n).lower()).lower() for old, x in zip(previous, q)]
        if not all(a >= b for a, b in zip(current, previous)):
            raise ArithmeticError("source increment sign undecided")
        increments.append(sum(a-b for a, b in zip(current, previous)).max(0).lower())
        if refine:
            scaled = sum((a-b)*f for a, b, f in zip(current, previous, factors))
            weighted.append(scaled.upper())
            if front:
                front_dc.append((scaled*(base+rf)).lower())
                sample = sum((d-w*t).max(0) for d, w, t in
                             zip(reversed(front_dc), reversed(weighted), tails))
                if preheat:
                    sample += (warm_dc-warm_peak*tail(period+(j+1)*dt)).max(0)
                front_rise = front_rise.max(sample).lower()
            trial = sum((p*base-w*t).max(0) for p, w, t in
                        zip(reversed(increments), reversed(weighted), tails))
        else:
            trial = sum(a*b for a, b in zip(reversed(increments), kernel))
        if preheat:
            trial += warm[j+1]
        previous = current
        rise = rise.max(trial).lower()
        if local:
            transient = sum(w*t for w, t in zip(reversed(weighted), tails))
            if preheat:
                transient += warm_peak*tail(period+(j+1)*dt)
            updated = _depth_floor(current, transient.upper(), base, rf)
            temperatures = [old.max(rise).max(x).min(20).lower()
                            for old, x in zip(temperatures, updated)]
        comparison = rise.max(front_rise).lower() if front else rise
        if comparison > arb('20.00001') or not rise <= 20:
            break
    if not rise.is_finite() or not comparison.is_finite():
        raise ArithmeticError("nonfinite lower bound")
    extra = dict(slow_percent=[m[0] for m in modes]) if paired else {}
    if preheat:
        extra.update(prior_s=str(period), total_s=str(period+dt*(j+1)))
    if front:
        extra.update(uniform_rise_K=str(rise), front_rise_K=str(front_rise))
    return dict(**extra, status="exit" if comparison > arb('20.00001') else "unresolved",
                step=j+1, elapsed_s=str(dt*(j+1)), comparison_rise_K=str(comparison))


def slow_band(max_ratio, drift_mW, *, segments=256, steps=96, drift_shape="mean_cosine", local=False):
    """Sufficient phase-advance limit for all slower nondecreasing drives.

    One preceding cycle, followed by a trough-to-crest ramp plus 1/8 cycle.
    Arbitrary pauses preclude reporting a wall-clock limit.
    """
    from fractions import Fraction
    if not isinstance(max_ratio, str):
        raise ValueError("supply the maximum ratio as a positive decimal string")
    result = check(segments, max_ratio, 2, refine=True, multiple=True, coupled=True,
                   front=True, preheat=True, steps=steps, drift_mW=drift_mW, drift_shape=drift_shape,
                   local=local)
    phase = 1+Fraction(5*result["step"], 8*steps)
    extra = {} if drift_shape == "mean_cosine" else dict(drift_shape=drift_shape)
    if local:
        extra.update(local=True)
    return dict(**extra, status=result["status"], max_ratio=max_ratio, drift_mW=drift_mW,
                segments=segments, steps=steps, limit_s=None,
                limit_cycles=str(phase) if result["status"] == "exit" else None,
                fastest_reference=result)


def shutter(*, segments, bits, **settings):
    """Fixed synthetic film only. Interpret parsed readings as exact nominal inputs."""
    from flint import arb, ctx
    from .guided_gate_floor import gate_bounds
    if type(segments) is not int or segments <= 0 or type(bits) is not int or bits < 64:
        raise ValueError("use positive depth count and at least 64 bits")
    report = gate_bounds(**settings)
    report.update(model="synthetic 532 nm film only", bits=bits, segments=segments,
                  initial="film and support in [300,320] K at gate timeline origin")
    if report["status"] == "inconsistent":
        return report
    with ctx.workprec(bits):
        dt = arb(settings["step_s"])
        floors = list(map(arb, report["suffix_W"]))
        result = _propagate(segments, dt, floors, *_mode()[1:], refine=True, paired=False,
                            multiple=True, coupled=True, front=True)
        report.update(status=result["status"], comparison=result)
        if result["status"] == "exit":
            report["limit_s"] = result["elapsed_s"]
    return report
