"""Incoherent power averages with affine dispersion and phase in vacuum."""
from decimal import Decimal
from flint import arb, acb, ctx
from .radial_band import _partial
from .radial_enclosure import _real, _complex, _tail


def _moments(coeff, mean, second, error):
    """Use either decomposition of T3 at both endpoints of the second moment."""
    a, b, c, d = coeff[:4]
    remainder = sum(abs(v) for v in coeff[4:])+error

    def at(u, endpoint):
        # T3 = -3t+4t³ = t-4t(1-t²). For |t|<=1, the residual
        # expectations are bounded by 4u and 4(1-u) respectively.
        linear = b+d if endpoint else b-3*d
        slack = 1-u if endpoint else u
        return a+c*(2*u-1)+arb(0, abs(linear)*mean+4*abs(d)*slack+remainder)

    # For either decomposition both one-sided limits are affine in u.
    center = at(0, False).union(at(second, False))
    edge = at(0, True).union(at(second, True))
    return center.intersection(edge)


def averages(*, radius_nm, wavelength_nm, core, edge, irradiance_W_m2, core_per_nm,
             edge_per_nm, offset_rad, slopes_rad_nm, half_nm, centroid_half_nm,
             disk_nm, count=16, bits=224, order=10, steps=20, degree=64, rms_nm=None, polynomial=False, quadrature=False):
    """Return support and centroid bounds in N, one per phase slope.

    Counter amplitude i exp(i(offset+slope*(wavelength-center))) at origin.
    All spectral weights are nonnegative and sum to one. Single-thread FLINT.
    """
    if type(quadrature) is not bool or (quadrature and not polynomial):
        raise ValueError("quadrature requires polynomial output")
    if type(polynomial) is not bool or not slopes_rad_nm or not all(type(v) is int and lo <= v <= hi for v, lo, hi in
                                   ((count, 2, 32), (order, 1, 16), (steps, 8, 128),
                                    (degree, 8, 128), (bits, 96, 512))):
        raise ValueError("require slopes and valid budgets")
    with ctx.workprec(bits):
        r, wave, light, offset, width, mean, disk = map(_real, (
            radius_nm, wavelength_nm, irradiance_W_m2, offset_rad, half_nm,
            centroid_half_nm, disk_nm))
        n, e, dn, de = map(_complex, (core, edge, core_per_nm, edge_per_nm))
        if not (wave > disk > width > 0 and r > 0 and light > 0 and mean >= 0):
            raise ValueError("invalid band, source or radius")
        if rms_nm is not None:
            rms = _real(rms_nm)
            if count < 4 or not rms >= 0:
                raise ValueError("require at least four nodes and nonnegative RMS")
            second = (rms/width)**2
            if not second < 1:
                second = arb(1)
        k = 2*arb.pi()/wave
        z = acb(0, 1)

        def profile(x):
            return r/(1+x/wave), n+dn*x, e+de*x

        real_r, real_n, real_e = profile(arb(0, width))
        if any(not (v.real > 0 and v.imag >= 0) for v in (real_n, real_e)):
            raise ValueError("require passive indices across the real band")

        def sample(x, majorant):
            radius, a, b = profile(x)
            return _partial(radius, k, a, b, z, order, steps, degree, majorant)

        bound, sca = sample(acb(arb(0, disk), arb(0, disk)), True)
        if not (bound.is_finite() and sca.is_finite()):
            raise ArithmeticError("unresolved analytic disk")
        tail = _tail(k*real_r, k, real_n, real_e, z, order, sca.upper())[0]*(1+width/wave)**2
        angles = [arb.pi()*(2*i+1)/(2*count) for i in range(count)]
        nodes = [width*t.cos() for t in angles]
        area = [sample(x, False)[0]*(1+x/wave)**2 for x in nodes]
        rem = (bound.upper()*(1+disk/wave)**2*disk/(disk-width)
               *(width/(disk-width))**count/2**(count-1))
        scale = light/10**18/299792458

        def evaluate(slope):
            y = [a*(offset+slope*x).cos() for a, x in zip(area, nodes)]
            coeff = [sum(v*(j*t).cos() for v, t in zip(y, angles))
                     *(1 if j == 0 else 2)/count for j in range(count)]
            residual = rem*(abs(slope)*disk).cosh()
            high = sum(abs(c) for c in coeff[2:])+residual+tail
            result = dict(support_N=scale*(coeff[0]+arb(0, high+abs(coeff[1]))),
                          centroid_N=scale*(coeff[0]+arb(0, high+abs(coeff[1])*mean/width)),
                          interpolation_N=scale*residual, tail_N=scale*tail)
            if rms_nm is not None:
                for key, limit in (("coupled_N", arb(1)), ("rms_N", second)):
                    value = scale*_moments(coeff, mean/width, limit, residual+tail)
                    result[key] = value.intersection(result["centroid_N"])
            if not all(v.is_finite() for v in result.values()):
                raise ArithmeticError("unresolved spectrum")
            if polynomial:
                result.update(coefficients_N=[scale*c for c in coeff],
                              remainder_N=scale*(residual+tail))
            if quadrature:
                # Offset + pi/2 uses the same analytic and partial-wave tails.
                shifted = [-a*(offset+slope*x).sin() for a, x in zip(area, nodes)]
                result["quadrature_N"] = [
                    scale*sum(v*(j*t).cos() for v, t in zip(shifted, angles))
                    *(1 if j == 0 else 2)/count for j in range(count)]
            return result

        return [evaluate(_real(s)) for s in slopes_rad_nm]


def _value_slope(coeff, x):
    """Evaluate a Chebyshev series and derivative on normalized support."""
    a, b, da, db = arb(1), x, arb(0), arb(1)
    value, slope = coeff[0]+coeff[1]*x, coeff[1]
    for c in coeff[2:]:
        da, db = db, 2*b+2*x*db-da
        a, b = b, 2*x*b-a
        value += c*b
        slope += c*db
    return value, slope


def hermite(*, coefficients_N, remainder_N, mean_limit, rms_limit, bits=224):
    """Enclose averages for |E[t]|<=mean_limit and E[t²]<=rms_limit².

    Use the polynomial and uniform residual from averages(polynomial=True).
    Both limits are dimensionless, normalized by wavelength half width.
    """
    if (type(bits) is not int or not 96 <= bits <= 512 or len(coefficients_N) < 4
            or not all(isinstance(c, arb) and c.is_finite() for c in coefficients_N)
            or not isinstance(remainder_N, arb) or not remainder_N.is_finite()
            or not remainder_N >= 0):
        raise ValueError("require a finite cubic or higher and absolute residual")
    with ctx.workprec(bits):
        mean, rms = map(_real, (mean_limit, rms_limit))
        u = rms*rms
        if not 0 <= mean < rms < 1:
            raise ValueError("require normalized centroid limit < RMS limit < 1")
        coeff = coefficients_N
        # Markov inequality of order three for each Chebyshev mode.
        bound = sum(abs(c)*j*j*(j*j-1)*(j*j-4)/15 for j, c in enumerate(coeff) if j >= 4)
        third = 24*coeff[3]+arb(0, bound)
        if not (third > 0 or third < 0):
            return dict(status="unresolved", reason="third derivative")
        witnesses, lower, upper = [], [], []
        for s in (-1, 1):
            endpoint = _value_slope(coeff, arb(s))[0]
            for m in (-mean, mean):
                x = (m-s*u)/(1-s*m)
                p = (m-x)/(s-x)
                y, dy = _value_slope(coeff, x)
                sample = p*endpoint+(1-p)*y+arb(0, remainder_N)
                witnesses.append(dict(endpoint=s, mean=m, interior=x, weight=p, force_N=sample))
                # P(t)-Q(t) has sign P'''(xi)*(t-s)*(t-x)^2.
                a = (endpoint-y-dy*(s-x))/(s-x)**2
                b = dy-2*a*x
                c = y-dy*x+a*x*x
                avg = c+arb(0, abs(b)*mean+remainder_N)+a*arb(0).union(u)
                if s*third > 0:
                    upper.append(avg.upper())
                else:
                    lower.append(avg.lower())
        lo = lower[0] if lower[0] > lower[1] else lower[1]
        hi = upper[0] if upper[0] < upper[1] else upper[1]
        return dict(status="bounded", force_N=lo.union(hi), witnesses=witnesses)


def phase_cost(*, coefficients_N, remainder_N, max_offset_rad, error_rad, rms_limit=1,
               bits=224):
    """Absolute force error for extra phase changes around the nominal law.

    The uniform bound max_offset_rad is relative to i. rms_limit bounds
    sqrt(E[t²]) on t in [-1,1]. No regularity of the extra phase is needed.
    """
    if (type(bits) is not int or not 96 <= bits <= 512 or len(coefficients_N) < 2
            or not all(isinstance(c, arb) and c.is_finite() for c in coefficients_N)
            or not isinstance(remainder_N, arb) or not remainder_N.is_finite()
            or not remainder_N >= 0):
        raise ValueError("expected finite linear or higher polynomial and absolute error")
    with ctx.workprec(bits):
        offset, error, rms = map(_real, (max_offset_rad, error_rad, rms_limit))
        if not (0 <= offset < arb.pi()/2 and error >= 0 and 0 <= rms <= 1):
            raise ValueError("nominal phase must stay within a quarter turn of i")
        a, b, *tail = coefficients_N
        average = abs(a)+abs(b)*rms+sum(abs(v) for v in tail)+remainder_N
        return average*(error**2/2+error*offset.tan())


def affine_cost(*, coefficients_N, remainder_N, offset_rad, excursion_rad, error_rad,
                mean_interval, rms_limit, bits=224):
    """Additional force cost for nominal phase offset+excursion*t relative to i.

    Supply an interval for E[t] and upper bound for sqrt(E[t²]).
    """
    if len(mean_interval) != 2 or type(bits) is not int or not 96 <= bits <= 512:
        raise ValueError("expected normalized centroid interval and supported precision")
    with ctx.workprec(bits):
        start, end = map(_real, mean_interval)
        if not (start >= -1 and end <= 1 and Decimal(mean_interval[0]) <= Decimal(mean_interval[1])):
            raise ValueError("invalid normalized centroid interval")
        offset, slope, error, rms = map(_real, (offset_rad, excursion_rad, error_rad, rms_limit))
        limit = abs(offset)+abs(slope)
        if not (limit < arb.pi()/2 and 0 <= rms <= 1 and error >= 0
                and len(coefficients_N) >= 2 and all(isinstance(c, arb) and c.is_finite()
                                                     for c in coefficients_N)
                and isinstance(remainder_N, arb) and remainder_N.is_finite() and remainder_N >= 0):
            raise ValueError("invalid nominal phase, polynomial or error")
        square = offset**2+2*offset*slope*start.union(end)+(slope*rms)**2
        if square < 0:
            raise ValueError("inconsistent first and second moments")
        ratio = arb(1) if limit.is_zero() else limit.tan()/limit
        a, b, *tail = coefficients_N
        scale = abs(a)+abs(b)*rms+sum(abs(c) for c in tail)+remainder_N
        # The same scale bounds the RMS of nominal force by Minkowski.
        cost = scale*(error**2/2+error*ratio*square.upper().sqrt())
        if not cost.is_finite():
            raise ArithmeticError("unresolved phase uncertainty")
        return cost
