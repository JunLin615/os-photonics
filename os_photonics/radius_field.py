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
        return dict(bits=bits, wavelength_nm=wave, disk=disk, direct=direct, theta=theta, samples=samples,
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

        return _contract(model, factors, norm)


def _contract(model, factors, norm):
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


def _moments(mid, half, degree):
    """Rows are T_j(mid + half*x) in the ordinary P_l(x) basis."""
    rows = [[arb(1)], [mid, half]]
    for j in range(1, degree):
        row = [arb(0)]*(j+2)
        for l, value in enumerate(rows[-1]):
            row[l] += 2*mid*value
            step = 2*half*value/(2*l+1)
            row[l+1] += (l+1)*step
            if l:
                row[l-1] += l*step
        for l, value in enumerate(rows[-2]):
            row[l] -= value
        rows.append(row)
    return rows


def annulus(*, model, band_deg, receiver, irradiance_W_m2):
    """Continuous full-azimuth projection for lab x, returned in sqrt(W).

    receiver[l] gives binary64 complex (S1,S2) coefficients in orthonormal
    Legendre modes on the band. Conjugation and unit normalization are internal.
    Use decimal strings or integers for the angles and forward irradiance.
    """
    with ctx.workprec(model["bits"]):
        lo, hi = map(_real, band_deg)
        intensity = _real(irradiance_W_m2)
        if not (0 <= lo < hi <= 180 and intensity > 0):
            raise ValueError("expected an ordered polar band and positive irradiance")
        if not len(receiver) or any(len(pair) != 2 for pair in receiver):
            raise ValueError("expected Legendre coefficient pairs")
        z = [[acb(complex(v).real, complex(v).imag) for v in pair] for pair in receiver]
        length = sum(abs(v)**2 for pair in z for v in pair).sqrt()
        if not (length.is_finite() and length > 0):
            raise ValueError("expected a nonzero finite receiver")
        high, low = [(theta*arb.pi()/180).cos() for theta in (lo, hi)]
        half = (high-low)/2
        if not half > 0:
            raise ArithmeticError("unresolved band width")
        rows = _moments((high+low)/2, half, model["order"])
        scale = (arb.pi()*intensity*arb("1e-18")).sqrt()*model["wavelength_nm"]/(2*arb.pi())
        # Integral of P_l against its unit-normalized version in d mu.
        weights = [scale*(2*half/(2*l+1)).sqrt() for l in range(len(rows))]
        factors = [[1j*sum(z[l][j].conjugate()*weights[l]*v
                           for l, v in enumerate(row[:len(z)]))/length
                    for row in rows] for j in range(2)]
        # Cauchy-Schwarz for a uniform componentwise amplitude tail.
        tail_norm = scale*(4*half).sqrt()
        result = _contract(model, factors, tail_norm)
        result["finite_projection"] = _contract(model, factors, arb(0))["enclosure"]
        # Parseval on the truncated polynomial. Bound each mode across
        # radius separately, then add the full tail once in L2.
        power = arb(0)
        modes = [[], []]
        for j in range(2):
            for l, weight in enumerate(weights):
                unit = [[acb(0)]*len(rows) for _ in range(2)]
                unit[j] = [weight*row[l] if l < len(row) else arb(0) for row in rows]
                amplitude = _contract(model, unit, arb(0))["enclosure"]
                modes[j].append(abs(amplitude).upper())
                power += abs(amplitude).upper()**2
        result["finite_mode_bounds"] = list(zip(*modes))
        result["receiver_norm"] = length
        result["norm_upper"] = (power.sqrt()+tail_norm*model["tail"]).upper()
        return result


def calibrated(*, model, band_deg, centers, errors, irradiance_W_m2):
    """Bound an unknown passive port calibrated on initial Legendre pairs.

    centers are binary64 receiver coefficients (conjugate the measured
    response to each unit probe). errors are decimal absolute disk radii.
    """
    with ctx.workprec(model["bits"]):
        if (not len(centers) or len(centers) != len(errors)
                or any(len(row) != 2 for row in list(centers)+list(errors))):
            raise ValueError("expected matched calibration pairs")
        radii = [[_real(e) for e in pair] for pair in errors]
        if not all(e >= 0 for pair in radii for e in pair):
            raise ValueError("negative calibration radius")
        minimum = arb(0)
        for pair, bounds in zip(centers, radii):
            for z, e in zip(pair, bounds):
                z = complex(z)
                gap = abs(acb(z.real, z.imag))-e
                if not gap.is_finite():
                    raise ValueError("invalid calibration center")
                if gap > 0:
                    minimum += gap.lower()**2
        if minimum > 1:
            return dict(status="incompatible")
        # A zero center gives zero projection. Use a unit probe only
        # to obtain the grid-dependent bounds in this case.
        zero = all(complex(v) == 0 for pair in centers for v in pair)
        raw = annulus(model=model, band_deg=band_deg, irradiance_W_m2=irradiance_W_m2,
                      receiver=[(1, 0)] if zero else centers)
        norm = arb(0) if zero else raw["receiver_norm"]
        modes = raw["finite_mode_bounds"]
        measured = sum((v*e for pair, bounds in zip(modes, radii)
                        for v, e in zip(pair, bounds)), arb(0))
        spare = (1-minimum.lower()).upper().sqrt()
        unseen = spare*sum((v*v for pair in modes[len(centers):] for v in pair), arb(0)).sqrt()
        # Recontract the finite series without the tail. Passivity bounds
        # the omitted multipoles for the whole receiver in one step.
        tail = raw["angular_tail"]
        err = arb(0, measured+unseen+tail)
        center = raw["finite_projection"]*norm
        result = center+acb(err, err)
        if not result.is_finite():
            raise ArithmeticError("unresolved calibration enclosure")
        return dict(status="outer_bound", enclosure=result, norm_upper=raw["norm_upper"],
                    measured=measured, unseen=unseen, angular_tail=tail, spare_norm=spare,
                    finite_center=center)
