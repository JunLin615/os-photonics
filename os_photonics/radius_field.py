"""Continuous radius bounds for finite coherent sums of spherical amplitudes."""
from flint import acb, arb, ctx
from .radial_enclosure import _angular_series, _complex, _real, _regular, _tail, _terms


def _coefficients(radius, k, core, edge, counter, order, steps, degree):
    pairs = _terms(k*radius, core, edge, order, steps, degree, _regular)
    driven = [(a*(1+(-1)**i*counter), b*(1-(-1)**i*counter))
              for i, (a, b) in enumerate(pairs)]
    return _angular_series(driven)


def prepare(*, radius_nm, half_nm, disk_nm, wavelength_nm, core, edge, counter,
            order=8, count=8, steps=12, degree=52, bits=192):
    """Enclose angular cosine coefficients on a real interval and complex disk.

    Inputs are decimal strings or integers. Use a single thread with FLINT.
    Complex continuation is applied only to the finite angular truncation.
    """
    if any(type(v) is not int or not a <= v <= b for v, a, b in
           ((order, 1, 16), (count, 2, 32), (steps, 8, 128), (degree, 8, 128), (bits, 96, 512))):
        raise ValueError("unsupported enclosure budget")
    with ctx.workprec(bits):
        r, h, d, wave = map(_real, (radius_nm, half_nm, disk_nm, wavelength_nm))
        n, e, z = map(_complex, (core, edge, counter))
        if not (wave > 0 and r > d and d > h and h > 0
                and all(v.real > 0 and v.imag >= 0 for v in (n, e))):
            raise ValueError("use R > disk > half width > 0 and passive media")
        k = 2*arb.pi()/wave
        interval = r+arb(0, h)
        # Only the amplitude tail is used, independent of finite-order scattering.
        tail = _tail(interval*k, k, n, e, z, order, arb(1))[2]
        args = k, n, e, z, order, steps, degree
        direct = _coefficients(interval, *args)
        disk = _coefficients(acb(r+arb(0, d), arb(0, d)), *args)
        theta = [arb.pi()*(2*i+1)/(2*count) for i in range(count)]
        samples = [_coefficients(r+h*t.cos(), *args) for t in theta]
        # For the Chebyshev nodal polynomial, |w| <= 2^(1-N) h^N
        # on the interval, |w| >= (d-h)^N on the complex circle.
        factor = d/(d-h)*(h/(d-h))**count/2**(count-1)
        return dict(bits=bits, disk=disk, direct=direct, theta=theta, samples=samples,
                    tail=tail, factor=factor, order=order)


def project(*, model, cosines, weights):
    """Sum w1*S1 + w2*S2 with fixed binary64 complex weights, no conjugation."""
    if not len(cosines) or len(cosines) != len(weights):
        raise ValueError("expected a matching weight pair at every cosine")
    with ctx.workprec(model["bits"]):
        degree = model["order"]
        factors = [[acb(0) for _ in range(degree+1)] for _ in range(2)]
        norm = arb(0)
        for mu, pair in zip(cosines, weights):
            if not -1 <= mu <= 1 or len(pair) != 2:
                raise ValueError("expected direction cosine and S1,S2 weights")
            x = arb(float(mu))
            basis = [arb(1), x]
            for _ in range(2, degree+1):
                basis.append(2*x*basis[-1]-basis[-2])
            for j, v in enumerate(pair):
                z = complex(v)
                w = acb(z.real, z.imag)
                norm += abs(w)
                for l, p in enumerate(basis):
                    factors[j][l] += w*p

        def read(row):
            return sum(w*z for axis, entries in zip(factors, row) for w, z in zip(axis, entries))

        samples = list(map(read, model["samples"]))
        n = len(samples)
        coeff = [sum(y*(j*t).cos() for y, t in zip(samples, model["theta"]))
                 *(1 if j == 0 else 2)/n for j in range(n)]
        # |T_j| <= 1 for real normalized radii. Contract the angular
        # spectrum first, retaining cancellation in each coefficient.
        variation = sum(abs(c) for c in coeff[1:])
        remainder = abs(read(model["disk"]))*model["factor"]
        tail = model["tail"]*norm
        direct = read(model["direct"])
        err = arb(0, variation+remainder+tail)
        raw = arb(0, tail)
        fitted = coeff[0]+acb(err, err)
        raw_field = direct+acb(raw, raw)
        if not all(z.is_finite() for z in (fitted, raw_field)):
            raise ArithmeticError("unresolved projected amplitude")
        return dict(enclosure=fitted, direct=raw_field, variation=variation,
                    interpolation_error=remainder, angular_tail=tail)
