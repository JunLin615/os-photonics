"""Ball enclosures for a nonmagnetic half-core sphere. Optional python-flint."""
from decimal import Decimal

from flint import acb, arb, ctx


def _real(value):
    if type(value) not in (str, int) or not Decimal(value).is_finite():
        raise ValueError("use finite decimal strings or integers")
    return arb(str(value))


def _complex(pair):
    a, b = pair
    return acb(_real(a), _real(b))


def _max(a, b):
    return (a+b+abs(a-b))/2


def _abs2(z):
    return z.real**2+z.imag**2


def _riccati(z, L, irregular=False):
    # ψ = z j_l(z), χ = -z y_l(z)
    s, c = z.sin(), z.cos()
    q = [c, c/z+s] if irregular else [s, s/z-c]
    for j in range(1, L):
        q.append((2*j+1)*q[-1]/z-q[-2])
    return q


def _convolve(a, b):
    result = [acb(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i+j] += x*y
    return result


def _step(y, v, t, h, n, slope, x, l, electric, degree):
    # Local complex coordinate z with radius 4 and step endpoint z=1.
    # State (y,v) where v=(dy/dt)/((l+1)p), p=ε or 1.
    size = 4*h
    lower = abs(n)-size*abs(slope)
    if not (t > size and lower > 0):
        raise ArithmeticError("Taylor disk reaches a singularity")
    emax = (abs(n)+size*abs(slope))**2
    pmin, pmax = (lower**2, emax) if electric else (arb(1), arb(1))
    M = h*_max((l+1)*pmax, (l/(t-size)**2+abs(x)**2*emax/(l+1))/pmin)
    remainder = _max(abs(y), abs(v))*(4*M).exp()/(3*4**degree)
    error = arb(0, remainder)
    eps = [n*n, 2*n*slope*h, (slope*h)**2]
    p = eps if electric else [acb(1)]
    r2 = [t*t, 2*t*h, h*h]
    B = _convolve(r2, p)
    C = [-x*x*a/(l+1) for a in _convolve(r2, eps)]
    C[0] += l
    Y, V = [y], [v]
    for j in range(degree):
        a = sum(val*V[j-i] for i, val in enumerate(p[:j+1]))
        b = sum(val*Y[j-i] for i, val in enumerate(C[:j+1]))
        d = sum(val*(j+1-i)*V[j+1-i] for i, val in enumerate(B[1:j+2], 1))
        Y.append(h*(l+1)*a/(j+1))
        V.append((h*b-d)/((j+1)*B[0]))
    return sum(Y)+acb(error, error), sum(V)+acb(error, error)


def _regular(z, order):
    # Ascending powers avoid subtracting nearly equal low-order waves
    # when z is an interval. Bound the remainder by a geometric series.
    values = []
    leading = z
    for l in range(order+1):
        term = total = acb(1)
        for m in range(1, 41):
            term = -term*z*z/(2*m*(2*l+2*m+1))
            total += term
        ratio = abs(z)**2/(2*41*(2*l+83))
        if not ratio < 1:
            raise ArithmeticError("unresolved regular expansion")
        err = arb(0, abs(term)*ratio/(1-ratio))
        values.append(leading*(total+acb(err, err)))
        leading = leading*z/(2*l+3)
    return values


def _terms(x, core, edge, order, steps, degree, regular=_riccati):
    q = core*x/2
    start = regular(q, order)
    psi = regular(x, order)
    chi = _riccati(x, order, True)
    h = arb(1)/(2*steps)
    slope = 2*(edge-core)
    for l in range(1, order+1):
        channels = []
        for electric in (True, False):
            y = start[l]
            v = core*x*(start[l-1]-l*y/q)/(l+1)
            if electric:
                v /= core**2
            for j in range(steps):
                t = arb(1)/2+j*h
                y, v = _step(y, v, t, h, core+j*h*slope, slope, x, l, electric, degree)
            w = (l+1)*v+l*y
            a = w*psi[l]-y*x*psi[l-1]
            b = w*chi[l]-y*x*chi[l-1]
            value = a/(a-acb(0, 1)*b)
            if not value.is_finite():
                raise ArithmeticError("unresolved radial matching")
            channels.append(value)
        yield tuple(channels)


def _tail(x, k, core, edge, z, L, scattering):
    # Same energy and exterior estimates as radialTail.cjs, in balls.
    l = L+1
    nmin = -_max(-core.real, -edge.real)
    emin = nmin**2-_max(core.imag, edge.imag)**2
    max2 = _max(_abs2(core), _abs2(edge))
    h = x*x/(2*l)
    if not (l*(l+1)*emin > x*x*max2**2 and l*(l+1) > x*x*max2 and h < 1):
        raise ArithmeticError("unresolved energy or series condition")
    D, t = 1/(1-h), h*l/(2*l+3)
    low = 1/arb(2).sqrt()-(D+2*h*D**2/l-1)
    lead = x
    for j in range(1, l+1):
        lead *= x*x/((2*j-1)*(2*j+1))
    high = lead*(1+arb(1)/l)*t.exp()*(1+2*t/(l+1))
    if not low > high:
        raise ArithmeticError("unresolved exterior denominator")
    coeff = high/(low-high)
    g = x*x/((2*l+1)*(2*l+3))
    ratio = x*x/(2*l+1)**2
    factor = 4*arb.pi()/k**2*(1+abs(z))**2*(2*l+1)
    ext = factor*coeff/(1-ratio)
    sca = factor*coeff**2/(1-g*ratio)
    # Squaring a ball around zero can include a negative lower endpoint.
    recoil = 2*(sca*scattering.upper()).sqrt()+sca
    amp = 2*(1+abs(z))*(2*l+1)*coeff/(1-ratio)
    return ext+recoil, ext+sca, amp


def enclose(*, radius_nm, wavelength_nm, core, edge, counter, irradiance_W_m2,
            order=8, steps=16, degree=56, bits=192, radius_error_nm=0):
    """Return Arb intervals in vacuum for decimal inputs, using exp(-iωt).

    Indices and reverse amplitude are (real, imaginary) decimal pairs.
    Force is signed along +z, torque assumes common lab spin +1.
    The first layer ends at R/2, the second ramps from core to edge.
    Run in a single thread because FLINT precision is global.
    """
    if not all(type(v) is int and a <= v <= b for v, a, b in
               [(order, 1, 16), (steps, 8, 128), (degree, 8, 128), (bits, 96, 512)]):
        raise ValueError("unsupported enclosure budget")
    with ctx.workprec(bits):
        core, edge, z = map(_complex, (core, edge, counter))
        R, wave, I = map(_real, (radius_nm, wavelength_nm, irradiance_W_m2))
        width = _real(radius_error_nm)
        if not width >= 0:
            raise ValueError("expected nonnegative radius uncertainty")
        R += arb(0, width)
        if not (R > 0 and wave > 0 and I > 0 and
                all(n.real > 0 and n.imag >= 0 for n in (core, edge))):
            raise ValueError("use positive scales and passive indices")
        k = 2*arb.pi()/wave
        x = k*R
        terms = list(_terms(x, core, edge, order, steps, degree,
                             _regular if width > 0 else _riccati))
        driven = []
        forward = backward = acb(0)
        scattering = absorption = arb(0)
        for l, (a, b) in enumerate(terms, 1):
            parity = (-1)**(l+1)
            u, v = 1+parity*z, 1-parity*z
            A, B = a*u, b*v
            driven.append((A, B))
            forward += (2*l+1)*(A+B)/2
            backward += (2*l+1)*parity*(A-B)/2
            factor = 2*arb.pi()*(2*l+1)/k**2
            scattering += factor*(_abs2(A)+_abs2(B))
            absorption += factor*((a.real-_abs2(a))*_abs2(u)+(b.real-_abs2(b))*_abs2(v))
        moment = arb(0)
        for l, (a, b) in enumerate(driven, 1):
            moment += (2*l+1)*(a*b.conjugate()).real/(l*(l+1))
            if l < order:
                c, d = driven[l]
                moment += l*(l+2)*(a*c.conjugate()+b*d.conjugate()).real/(l+1)
        area = 4*arb.pi()/k**2*((forward-z.conjugate()*backward).real-moment)
        df, da, amp = _tail(x, k, core, edge, z, order, scattering)
        scale = I/10**18/299792458
        force = scale*(area+arb(0, df))
        torque = scale*(absorption+arb(0, da))/10**9/k
        if not all(v.is_finite() for v in (force, torque, amp)):
            raise ArithmeticError("unresolved interval propagation")
        return dict(force_N=force, spin_torque_Nm=torque, driven=driven, amplitude_tail=amp)


def _angular_series(driven):
    """Generate cosine coefficients algebraically in increasing harmonic order."""
    size = len(driven)+1
    prev = [arb(0)]*size
    p = [arb(1)]+[arb(0)]*(size-1)
    S1, S2 = [acb(0)]*size, [acb(0)]*size
    for l, (a, b) in enumerate(driven, 1):
        # cos θ cos(mθ) = [cos((m+1)θ)+cos((m-1)θ)]/2.
        cp = [arb(0)]*size
        for m in range(l):
            cp[m+1] += p[m]/2
            cp[abs(m-1)] += p[m]/2
        factor = arb(2*l+1)/(l*(l+1))
        for m in range(l+1):
            tau = l*cp[m]-(l+1)*prev[m]
            S1[m] += factor*(a*p[m]+b*tau)
            S2[m] += factor*(b*p[m]+a*tau)
        prev, p = p, [((2*l+1)*c-(l+1)*v)/l for c, v in zip(cp, prev)]
    return S1, S2


def slit(result, *, angles_deg, half_deg, offset_deg=0, gain=(1, 0), bits=224):
    """Enclose uniform polar-angle averages of the standing S1 and S2.

    Supply the unmodified enclose result. All angles and gain components
    use decimal strings or integers. The gain multiplies the complex mean.
    """
    if type(bits) is not int or not 96 <= bits <= 512:
        raise ValueError("expected 96–512 bits")
    with ctx.workprec(bits):
        half, offset = _real(half_deg), _real(offset_deg)
        gain = _complex(gain)
        if not 0 <= half <= 90:
            raise ValueError("expected half width in [0,90]")
        series = _angular_series(result["driven"])
        rad = arb.pi()/180
        weights = [arb(1)]
        for m in range(1, len(series[0])):
            t = m*half*rad
            weights.append(arb(1) if half == 0 else t.sin()/t)
        tail = arb(0, result["amplitude_tail"])
        rows = []
        for angle in angles_deg:
            center = _real(angle)+offset
            if not half <= center <= 180-half:
                raise ValueError("shifted slit outside polar range")
            factors = [w*(m*center*rad).cos() for m, w in enumerate(weights)]
            values = tuple(gain*(sum(c*f for c, f in zip(channel, factors))+acb(tail, tail))
                           for channel in series)
            if not all(v.is_finite() for v in values):
                raise ArithmeticError("unresolved slit integral")
            rows.append(values)
        return rows
