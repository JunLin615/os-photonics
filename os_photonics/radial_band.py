"""Continuous force bounds for nondispersive spherical profiles. Requires python-flint."""
from flint import arb, acb, ctx
from .radial_enclosure import _terms, _regular, _complex, _real, _tail


def _partial(radius, k, n, edge, z, order, steps, degree, majorant):
    driven = []
    scattering = arb(0)
    total = arb(0)
    for l, (a, b) in enumerate(_terms(k*radius, n, edge, order, steps, degree, _regular), 1):
        p = (-1)**(l+1)
        a, b = a*(1+p*z), b*(1-p*z)
        driven.append((a, b))
        scattering += (2*l+1)*(abs(a)**2+abs(b)**2)
        if majorant:
            total += (2*l+1)*(1+abs(z))*(abs(a)+abs(b))/2
        else:
            total += (2*l+1)*((a+b)-p*z.conjugate()*(a-b)).real/2

    def product(u, v):
        # The continuation of conjugate(v) is conjugate(v(conjugate(r))).
        # Both factors have the same disk available, independently.
        return -abs(u)*abs(v) if majorant else (u*v.conjugate()).real

    for l, (a, b) in enumerate(driven, 1):
        total -= (2*l+1)*product(a, b)/(l*(l+1))
        if l < order:
            c, d = driven[l]
            total -= l*(l+2)*(product(a, c)+product(b, d))/(l+1)
    return total*4*arb.pi()/k**2, scattering*2*arb.pi()/k**2


def force_band(*, radius_nm, radius_half_nm, wavelength_nm, wavelength_half_nm,
               core, edge, counter, irradiance_W_m2, disk_nm, count=8, order=10,
               steps=20, degree=64, bits=224, centroid_half_nm=None):
    """Force in N for all independent radius/wavelength combinations.

    Pass real decimal strings or integers and complex pairs. The two
    indices, drive ratio at the origin and irradiance are constant.
    Optional centroid_half_nm bounds the mean wavelength offset at fixed radius.
    """
    if not all(type(v) is int and lo <= v <= hi for v, lo, hi in
               ((count, 2, 32), (order, 1, 16), (steps, 8, 128), (degree, 8, 128),
                (bits, 96, 512))):
        raise ValueError("unsupported interpolation or enclosure budget")
    with ctx.workprec(bits):
        r, dr, wave, dw, disk, light = map(_real, (radius_nm, radius_half_nm, wavelength_nm,
                                                 wavelength_half_nm, disk_nm, irradiance_W_m2))
        n, e, z = map(_complex, (core, edge, counter))
        if not (r > disk > 0 and dr >= 0 and wave > dw >= 0 and light > 0 and
                all(v.real > 0 and v.imag >= 0 for v in (n, e))):
            raise ValueError("require passive media and valid radius and wavelength intervals")
        half = ((dr*wave+r*dw)/(wave-dw)).upper()
        if not disk > half:
            raise ValueError("disk must cover equivalent radii")
        k = 2*arb.pi()/wave
        args = (k, n, e, z, order, steps, degree)
        bound, sca = _partial(acb(r+arb(0, disk), arb(0, disk)), *args, True)
        if not (bound.is_finite() and sca.is_finite()):
            raise ArithmeticError("unresolved complex disk")
        tail = _tail(k*(r+arb(0, half)), k, n, e, z, order, sca.upper())[0]
        theta = [arb.pi()*(2*i+1)/(2*count) for i in range(count)]
        samples = [_partial(r+half*t.cos(), *args, False)[0] for t in theta]
        coeff = [sum(y*(j*t).cos() for y, t in zip(samples, theta))
                 *(1 if j == 0 else 2)/count for j in range(count)]
        rem = bound.upper()*disk/(disk-half)*(half/(disk-half))**count/2**(count-1)
        variation = sum(abs(c) for c in coeff[1:])
        scale = light/10**18/299792458
        area = coeff[0]+arb(0, variation+rem+tail)
        force = scale*area*(1+arb(0, dw/wave))**2
        if not force.is_finite():
            raise ArithmeticError("unresolved band")
        result = dict(force_N=force, interpolation_N=scale*rem, tail_N=scale*tail,
                      variation_N=scale*variation, effective_half_nm=half)
        if centroid_half_nm is not None:
            mean = _real(centroid_half_nm)
            if not (dr.is_zero() and dw > 0 and mean >= 0):
                raise ValueError("centroid requires fixed radius, nonzero band and nonnegative error")
            # u = (lambda-lambda0)/lambda0. Multiply by (1+u)^2
            # before averaging the affine equivalent-radius dependence.
            slope = coeff[1]*r/half
            curvature = coeff[0]-slope
            second = arb(0).union((dw/wave)**2)
            high = sum(abs(c) for c in coeff[2:])+rem+tail
            exact = coeff[0]+curvature*second+arb(0, high*(1+dw/wave)**2)
            uncertain = exact+arb(0, abs(2*coeff[0]-slope)*mean/wave)
            if not uncertain.is_finite():
                raise ArithmeticError("unresolved mean force")
            result.update(centered_N=scale*exact, centroid_N=scale*uncertain)
        return result


def phase_bounds(*, support_N, average_N, error_rad, bits=224):
    """Bound an equal-amplitude drive i*exp(i*delta), |delta| <= error_rad.

    Use pointwise and averaged Arb force bounds for reverse amplitude i.
    Both inputs must cover the same sphere and normalized incoherent spectrum.
    """
    if not (type(bits) is int and 96 <= bits <= 512
            and all(isinstance(v, arb) and v.is_finite() for v in (support_N, average_N))
            and support_N.overlaps(average_N)):
        raise ValueError("expected overlapping finite force intervals")
    with ctx.workprec(bits):
        error = _real(error_rad)
        if not error >= 0:
            raise ValueError("negative phase error")
        low = error.cos() if error < arb.pi() else arb(-1)
        common = low.union(arb(1))*average_N
        middle = (1+low)/2
        arbitrary = middle*average_N+arb(0, (1-low)*abs(support_N)/2)
        return dict(common_N=common, varying_N=arbitrary)
