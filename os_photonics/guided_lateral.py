"""Strip-averaged nonlinear heating with lateral and depth diffusion."""
from .film_loads import _finite
from .guided_cap import cap_response
from .guided_feedback import thermal_matrix, pump_jacobian
from .guided_time import _absorption


def _cosines(modes, strips):
    import numpy as np
    m = np.arange(modes+1)
    basis = np.cos(np.outer(m, (np.arange(strips)+.5)*np.pi/strips))*np.sinc(m[:, None]/(2*strips))
    basis[(m != 0) & (m % strips == 0)] = 0.
    return m, basis


def strip_response(*, thermal, length_m, strips, modes, frequencies_Hz):
    """Return complex K/W arrays [frequency, strip, cell, source strip, source cell].

    length_m is the x span. Each equal strip is uniform along y across
    the remaining width area_m2/length_m. modes is the inclusive maximum
    insulated cosine order. Powers are total watts in each source cell.
    """
    import numpy as np
    m, basis, transfer = _strip_modes(thermal, length_m, strips, modes, frequencies_Hz)
    n = thermal["count"]
    pairs = np.einsum("mi,mj,m->mij", basis, basis, (1.+(m != 0))/thermal["area_m2"])
    result = transfer @ pairs.reshape(modes+1, -1)
    return result.reshape(len(frequencies_Hz), n, n, strips, strips).transpose(0, 3, 1, 4, 2)


def _strip_modes(thermal, length_m, strips, modes, frequencies_Hz):
    import numpy as np
    if (not _finite(length_m) or length_m <= 0 or type(strips) is not int or strips < 1
            or type(modes) is not int or modes < 0 or not isinstance(frequencies_Hz, (list, tuple))
            or not frequencies_Hz or not all(_finite(f) and f >= 0 for f in frequencies_Hz)):
        raise ValueError("check strip dimensions, cosine orders and frequencies")
    thermal_matrix(**thermal, frequency_Hz=0.)
    n = thermal["count"]
    m, basis = _cosines(modes, strips)
    h, k, c = (thermal[key] for key in ("height_m", "conductivity_W_mK", "capacity_J_m3K"))
    w = 2*np.pi*np.asarray(frequencies_Hz)[:, None]
    lateral = (np.pi*m/length_m)**2
    a = h*np.sqrt(lateral+1j*w*c/k)
    columns = []
    for p in np.eye(n):
        # Each order has a different bare support argument.
        values = []
        for omega, arg in zip(w[:, 0], a):
            r = cap_response(**thermal["cap"], support_argument=arg, support_resistance=h/k,
                             lateral_per_m2=lateral, omega=float(omega), slices=n,
                             source_fractions=p.tolist())
            values.append(list(r["slices_m2K_W"]))
        columns.append(values)
    transfer = np.asarray(columns).transpose(1, 2, 0, 3)
    return m, basis, transfer


def _segments(edges, strips, modes):
    import numpy as np
    x = np.asarray(edges)
    if (x.shape != (strips+1,) or x.dtype.kind not in "fiu" or x[0] != 0 or x[-1] != 1
            or not np.all(np.diff(x.astype(float)) > 0)):
        raise ValueError("edges must increase from 0 to 1")
    m = np.arange(modes+1)[:, None]
    x = x.astype(float)
    return np.cos(m*(x[1:]+x[:-1])*np.pi/2)*np.sinc(m*np.diff(x)/2)


def _project(thermal, length_m, strips, modes, frequencies, edges):
    import numpy as np
    m, basis, transfer = _strip_modes(thermal, length_m, strips, modes, frequencies)
    if edges is not None:
        basis = _segments(edges, strips, modes)
    kernel = transfer*(1.+(m != 0))/thermal["area_m2"]

    def project(power):
        source = power.transpose(0, 2, 1) @ basis.T
        return np.einsum("fabm,fbm->fam", kernel, source)

    return basis, project


def lateral_cycle(*, pump, thermal, length_m, incident_W, peak_W, frequency_Hz, bath_K,
                  modes, order, phases, steps, tolerance_K, independent=False, edges=None):
    """Iterate piecewise uniform strip absorption at fixed thickness.

    incident_W and peak_W hold DC and cosine amplitudes in watts per
    strip. Temperature and absorbed power series use exp(+i m Omega t)
    without doubling. independent omits lateral diffusion between strips.
    edges optionally supplies normalized strip boundaries from 0 to 1.
    The returned cosine_K coefficients evaluate rise at normalized x
    by multiplication with cos(pi*m*x), including the zero mode.
    """
    import numpy as np
    dc, ac = map(np.asarray, (incident_W, peak_W))
    if (not all(a.ndim == 1 and a.size and a.dtype.kind in "fiu" and np.isfinite(a).all()
                for a in (dc, ac)) or dc.shape != ac.shape or np.any(dc < abs(ac.astype(float)))
            or not all(type(i) is int and i > 0 for i in (order, phases, steps)) or phases <= 2*order
            or type(independent) is not bool or not _finite(bath_K)
            or not all(_finite(v) and v > 0 for v in (tolerance_K, frequency_Hz))
            or not np.isclose(thermal["cap"]["thickness_m"], pump["thickness_nm"]*1e-9, rtol=1e-12, atol=0)):
        raise ValueError("check nonnegative strip powers, common thickness, phases and iteration")
    strips, n = len(dc), thermal["count"]
    frequencies = [j*frequency_Hz for j in range(order+1)]
    if independent:
        if edges is not None:
            raise ValueError("independent columns require equal strips with edges omitted")
        g = strip_response(thermal=thermal, length_m=length_m, strips=1, modes=0,
                           frequencies_Hz=frequencies)[:, 0, :, 0, :]*strips
    else:
        basis, project = _project(thermal, length_m, strips, modes, frequencies, edges)
    temp = np.full((phases, strips, n), float(bath_K))
    pump_jacobian(**pump, temperature_K=temp[0, 0])
    light = dc+ac*np.cos(np.arange(phases)[:, None]*2*np.pi/phases)
    lo, hi = pump["valid_K"]
    for i in range(steps):
        absorption = _absorption(pump, temp.reshape(-1, n)).reshape(temp.shape)
        if not np.isfinite(absorption).all() or absorption.min() < 0 or absorption.sum(axis=2).max() > 1:
            return dict(status="unresolved_absorption")
        q = np.fft.rfft(light[:, :, None]*absorption, axis=0, norm="forward")[:order+1]
        if independent:
            rise = q @ g.transpose(0, 2, 1)
        else:
            coeff = project(q)
            rise = (coeff @ basis).transpose(0, 2, 1)
        new = bath_K+np.fft.irfft(rise, n=phases, axis=0, norm="forward")
        residual = float(abs(new-temp).max())
        info = dict(steps=i+1, residual_K=residual)
        if not lo <= new.min() <= new.max() <= hi:
            return dict(info, status="unresolved_range", stage="samples")
        temp = new
        if residual <= tolerance_K:
            break
    else:
        return dict(info, status="unresolved")
    center = bath_K+rise[0].real
    change = 2*abs(rise[1:]).sum(axis=0)
    interval = [float((center-change).min()), float((center+change).max())]
    if interval[0] < lo or interval[1] > hi:
        return dict(info, status="unresolved_range", stage="harmonics")
    return dict(info, status="computed", power_W=q, temperature_rise_K=rise, interval_K=interval,
                cosine_K=None if independent else coeff)


def strip_opd(*, thermal, length_m, frequency_Hz, modes, power_W,
              E_Pa, nu, density_kg_m3, mass_per_s, alpha_per_K, edges=None, cosine=False):
    """Return reflected support paths [harmonic, strip] in metres.

    Set cosine=True to return mode coefficients instead of segment means.
    Input rows contain DC then positive Fourier orders of absorbed
    watts per strip and layer. Use the constrained guided_patch solid.
    """
    import numpy as np

    q = np.asarray(power_W)
    if (q.ndim != 3 or not q.size or q.shape[2] != thermal["count"]
            or q.dtype.kind not in "fiuc" or not np.isfinite(q).all() or np.any(q[0].imag)
            or type(modes) is not int or modes < 0 or not _finite(alpha_per_K)
            or not _finite(nu) or not -1 < nu < .5
            or not all(_finite(x) and x > 0 for x in
                       (E_Pa, density_kg_m3, mass_per_s, length_m, frequency_Hz))):
        raise ValueError("check Fourier powers, geometry, positive damping and elastic constants")
    thermal_matrix(**thermal, frequency_Hz=0.)
    h, k, c = (thermal[key] for key in ("height_m", "conductivity_W_mK", "capacity_J_m3K"))
    m, basis = _cosines(modes, q.shape[1])
    if edges is not None:
        basis = _segments(edges, q.shape[1], modes)
    lateral = (np.pi*m/length_m)**2
    support = []
    for j, source in enumerate(q):
        w = 2*np.pi*j*frequency_Hz
        a = h*np.sqrt(lateral+1j*w*c/k)
        flux = np.zeros(len(m), complex)
        for p, column in zip(np.eye(q.shape[2]), (basis @ source).T):
            r = cap_response(**thermal["cap"], support_argument=a, support_resistance=h/k,
                             lateral_per_m2=lateral, omega=float(w), slices=None,
                             source_fractions=p.tolist())
            flux += r["flux_ratio"]*column
        support.append((1.+(m != 0))*flux)
    paths = _opd_modes(thermal, length_m, frequency_Hz, np.asarray(support),
                       E_Pa, nu, density_kg_m3, mass_per_s, alpha_per_K)
    if not np.isfinite(paths).all():
        raise ValueError("unresolved strip support path")
    return paths if cosine else paths @ basis


def strip_bands(*, thermal, length_m, frequency_Hz, modes, power_W, bath_K,
                coating, mechanics, samples, orders, edges=None, midpoints=None):
    """Local reflected fields for prescribed strip powers, before aperture weighting.

    midpoints selects a uniform grid for the continuous truncated fields.
    With midpoints omitted, evaluate at segment means as before.
    """
    import numpy as np

    paths = strip_opd(thermal=thermal, length_m=length_m, frequency_Hz=frequency_Hz,
                      modes=modes, power_W=power_W, edges=edges, cosine=True, **mechanics)
    freq = [j*frequency_Hz for j in range(len(paths))]
    basis, project = _project(thermal, length_m, np.shape(power_W)[1], modes, freq, edges)
    coeff = project(np.asarray(power_W))
    return _bands(thermal, paths, coeff, basis, bath_K, coating, samples, orders, midpoints)


def modal_bands(*, thermal, length_m, frequency_Hz, cosine_K, support_W, bath_K,
                coating, mechanics, samples, orders, midpoints):
    """Read probe sidebands from temperature and support heat cosine modes.

    Supply rises [harmonic,layer,mode] and heat [harmonic,mode] in
    equivalent full-face watts. The paths include support motion only.
    """
    import numpy as np

    coeff, flux = np.asarray(cosine_K), np.asarray(support_W)
    if (coeff.ndim != 3 or not coeff.size or coeff.shape[1] != thermal["count"]
            or flux.shape != coeff.shape[::2] or midpoints is None
            or not all(a.dtype.kind in "fiuc" and np.isfinite(a).all() and not np.any(a[0].imag)
                       for a in (coeff, flux))
            or not all(_finite(v) and v > 0 for v in (frequency_Hz, length_m, mechanics["E_Pa"],
                       mechanics["density_kg_m3"], mechanics["mass_per_s"]))
            or not _finite(mechanics["alpha_per_K"]) or not _finite(mechanics["nu"])
            or not -1 < mechanics["nu"] < .5):
        raise ValueError("check mode arrays, dimensions and damped support")
    thermal_matrix(**thermal, frequency_Hz=0.)
    paths = _opd_modes(thermal, length_m, frequency_Hz, flux, **mechanics)
    return _bands(thermal, paths, coeff, None, bath_K, coating, samples, orders, midpoints)


def _opd_modes(thermal, length_m, frequency_Hz, flux, E_Pa, nu, density_kg_m3, mass_per_s, alpha_per_K):
    import numpy as np
    from .guided_patch import _transfer
    h, k, c = (thermal[key] for key in ("height_m", "conductivity_W_mK", "capacity_J_m3K"))
    mu = E_Pa/(2*(1+nu))
    axial = 2*mu*(1-nu)/(1-2*nu)
    scale = -2*h*h*alpha_per_K*(1+nu)/((1-nu)*k*thermal["area_m2"])
    lateral = (np.pi*np.arange(flux.shape[1])/length_m)**2
    w = 2*np.pi*frequency_Hz*np.arange(len(flux))[:, None]
    a = h*np.sqrt(lateral+1j*w*c/k)
    b = h*np.sqrt((mu*lateral+density_kg_m3*(-w*w+1j*w*mass_per_s))/axial)
    return scale*flux*_transfer(a, b)[0]


def _bands(thermal, paths, coeff, basis, bath_K, coating, samples, orders, midpoints):
    import numpy as np
    from .guided_periodic import _stack
    modes = paths.shape[1]-1
    count = len(paths)
    if (type(samples) is not int or samples <= 2*(count-1) or not _finite(bath_K)
            or not isinstance(orders, (tuple, list)) or not orders
            or any(type(j) is not int or abs(j)*2 >= samples for j in orders)
            or len(coating["layers"]) != 1 or not _finite(coating["reference_K"])
            or not all(_finite(coating[k]) and coating[k] > 0 for k in ("substrate_n", "wavelength_nm"))):
        raise ValueError("check phase sampling, orders and optical constants")
    layer = coating["layers"][0]
    lo, hi = coating["valid_K"]
    if (layer["expansion_per_K"] != 0 or not _finite(lo) or not _finite(hi)
            or not 0 < lo <= coating["reference_K"] <= hi
            or not all(_finite(layer[k]) for k in ("thickness_nm", "n", "dn_dK"))
            or not np.isclose(layer["thickness_nm"]*1e-9, thermal["cap"]["thickness_m"], atol=0, rtol=1e-12)
            or min(layer["n"]+layer["dn_dK"]*(t-coating["reference_K"]) for t in (lo, hi)) <= 0):
        raise ValueError("require matched fixed thickness and a positive probe index")
    common = paths[:, :1]
    if midpoints is None:
        rise = (coeff @ basis).transpose(0, 2, 1)
        paths = paths @ basis
    else:
        if type(midpoints) is not int or midpoints <= modes//2:
            raise ValueError("need more than half the lateral order in midpoint samples")
        rise = _midpoint_series(coeff, midpoints).transpose(0, 2, 1)
        paths = _midpoint_series(paths, midpoints)
    center = bath_K+rise[0].real
    variation = 2*abs(rise[1:]).sum(axis=0)
    if (center-variation).min() < lo or (center+variation).max() > hi:
        return dict(status="unresolved_range")
    def sample(x):
        return np.fft.irfft(x, n=samples, axis=0, norm="forward")
    def piece(start):
        local = rise[:, start:start+256]
        count = local.shape[1]
        temp = bath_K+sample(local)
        index = layer["n"]+layer["dn_dK"]*(temp-coating["reference_K"])
        wavelength = coating["wavelength_nm"]
        phase = 2*np.pi*layer["thickness_nm"]/(wavelength*thermal["count"])
        r, _ = _stack(index.reshape(samples*count, -1), coating["substrate_n"], phase)
        reflection = r.reshape(samples, count)
        def bands(x):
            return np.fft.fft(x, axis=0, norm="forward")[list(orders)]
        fixed = bands(reflection)
        path = sample(paths[:, start:start+count])*(2j*np.pi*1e9/wavelength)
        change = bands(reflection*np.expm1(path))
        uniform = bands(reflection*np.expm1(sample(common)*(2j*np.pi*1e9/wavelength)))
        return fixed, change, uniform
    fixed, change, common = np.concatenate([piece(i) for i in range(0, paths.shape[1], 256)], axis=2)
    if not np.isfinite([fixed, change, common]).all():
        raise ValueError("nonfinite strip fields")
    return dict(status="computed", orders=list(orders), opd_m=paths, fixed=fixed,
                change=change, total=fixed+change, common_change=common, common_total=fixed+common)


def _midpoint_series(coeff, size):
    """Complex cosine series at (j+1/2)/size, degree below 2*size."""
    import numpy as np
    mode = np.arange(1, coeff.shape[-1])
    padded = np.zeros(coeff.shape[:-1]+(2*size,), complex)
    padded[..., 0] = coeff[..., 0]
    phase = np.exp(1j*np.pi*mode/(2*size))
    padded[..., mode] += .5*phase*coeff[..., 1:]
    padded[..., -mode] += .5*phase.conj()*coeff[..., 1:]
    return np.fft.ifft(padded, norm="forward")[..., :size]
