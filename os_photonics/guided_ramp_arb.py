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


def _lower(rise, n, *, refine=False):
    """Pointwise fractional absorption per unit normalized depth in each cell."""
    from flint import acb, arb
    b = 2*arb.pi()*101/532
    slope = acb('-.003', '.004')
    index = acb('2.1', '.08')+slope*((rise+20)/2)
    delta = abs(slope)*((20-rise)/2)
    wave = b*index
    rear = arb('1.52')

    def value(z):
        return (wave*z).cos()-acb(0, 1)*(rear/index)*(wave*z).sin()

    derivative = -wave*wave.sin()-acb(0, 1)*b*rear*wave.cos()
    wronskian = abs(acb(0, 1)*b*value(1)-derivative)
    left = _envelope(index, wave, 1)
    right = _envelope(index, wave, rear)
    norm = b*b*left*right*delta*(2*abs(index)+delta)/wronskian
    if not norm < 1:
        raise ArithmeticError("inverse not established")
    defect = right*(norm/(1-norm)+abs(wave)/(2*n))
    # With a uniform lower rise, n_real >= 2.04 and k >= .08+.004*rise.
    factor = b*2*arb('2.04')*(arb('.08')+arb('.004')*rise)*(2*b/wronskian)**2
    if refine:
        lower, r = zip(*_edges(index, wave, rear, n, right))
        l = [a for _, a in _edges(index, wave, 1, n, left)][::-1]
        coeff = (norm/(left*right*n)).upper()
        error = [(right*norm/(1-norm)).upper()]*n
        for _ in range(4):
            response = _kernel(l, r, [a+e for a, e in zip(r, error)])
            error = [old.min(coeff*x).upper() for old, x in zip(error, response)]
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


def check(n, ratio=None, stop=0, *, refine=False):
    """24 equal steps from trough through stop/16 cycles after crest, or a constant floor."""
    from flint import arb
    if type(refine) is not bool:
        raise ValueError("refine must be boolean")
    if type(n) is not int or n <= 0 or type(stop) is not int or not 0 <= stop <= 4:
        raise ValueError("check segment count and stop index")
    tau, rate, base, peak = _mode()
    if ratio is None:
        dt = tau/4
        powers = [arb('.8')]*24
    else:
        if not arb(ratio).is_finite() or not arb(ratio) > 0:
            raise ValueError("positive frequency ratio required")
        period = arb('.0004')/(arb(ratio)*arb(1000).sqrt())
        length = arb(8+stop)/16
        dt = length*period/24
        end = (arb.pi()*stop/8).cos()
        powers = [arb('.6')+arb('.36')*(arb.pi()*(2*j*length/24-1)).cos().min(end) for j in range(24)]
    kernel = [(base-peak*(-rate*dt*j).exp()).max(0).lower() for j in range(1, 25)]
    if refine:
        rf = arb('101e-9')/(arb('1.5')*arb('1e-8'))
        factors = [(base+rf*(2*j+1)/(2*n))/(base+rf) for j in range(n)]
        tails = [peak*(-rate*dt*j).exp() for j in range(1, 25)]
        weighted = []
    previous = [arb(0)]*n
    increments = []
    rise = arb(0)
    for j, power in enumerate(powers):
        q = _lower(rise, n, refine=refine)
        current = [old.max((power*x/n).lower()).lower() for old, x in zip(previous, q)]
        if not all(a >= b for a, b in zip(current, previous)):
            raise ArithmeticError("source increment sign undecided")
        increments.append(sum(a-b for a, b in zip(current, previous)).max(0).lower())
        if refine:
            weighted.append(sum((a-b)*f for a, b, f in zip(current, previous, factors)).upper())
            trial = sum((p*base-w*t).max(0) for p, w, t in
                        zip(reversed(increments), reversed(weighted), tails))
        else:
            trial = sum(a*b for a, b in zip(reversed(increments), kernel))
        previous = current
        rise = rise.max(trial).lower()
        if rise > arb('20.00001') or not rise <= 20:
            break
    if not rise.is_finite():
        raise ArithmeticError("nonfinite lower bound")
    return dict(status="exit" if rise > arb('20.00001') else "unresolved",
                step=j+1, elapsed_s=str(dt*(j+1)), comparison_rise_K=str(rise))
