"""Incoherent power averages with affine dispersion and phase in vacuum."""
from flint import arb, acb, ctx
from .radial_band import _partial
from .radial_enclosure import _real, _complex, _tail


def averages(*, radius_nm, wavelength_nm, core, edge, irradiance_W_m2, core_per_nm,
             edge_per_nm, offset_rad, slopes_rad_nm, half_nm, centroid_half_nm,
             disk_nm, count=16, bits=224, order=10, steps=20, degree=64):
    """Return support and centroid bounds in N, one per phase slope.

    Counter amplitude i exp(i(offset+slope*(wavelength-center))) at origin.
    All spectral weights are nonnegative and sum to one. Single-thread FLINT.
    """
    if not slopes_rad_nm or not all(type(v) is int and lo <= v <= hi for v, lo, hi in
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
            if not all(v.is_finite() for v in result.values()):
                raise ArithmeticError("unresolved spectrum")
            return result

        return [evaluate(_real(s)) for s in slopes_rad_nm]
