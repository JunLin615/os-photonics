"""Periodic strip feedback using a resolved depth profile of electrical loss."""
from .film_loads import _finite
from .guided_absorption_shape import _waves
from .guided_feedback import pump_jacobian
from .guided_lateral import _segments
from .guided_moment_transfer import _kernel, _evaluate
from .guided_time import _absorption


def _profile(pump, temp, degree):
    """Vectorized centered electric intensity moments."""
    import numpy as np
    waves = _waves(pump, temp.T, np.zeros_like(temp.T))
    z, r = (np.array([v[j].c for v in waves]).T for j in (0, 1))
    if max(abs(z.real).max(), abs(z.imag).max()) > 8:
        raise ValueError("phase too large for centered series")
    # Combine each pair of exponentials before integrating monomials.
    real = np.ones_like(z.real)
    imag = r.conj()
    mag = abs(r)**2
    weights = np.zeros(temp.shape+(degree+1,))
    p = np.arange(degree+1)
    for j in range(160):
        value = real*(1+(-1)**j*mag)+2*imag.real
        weights += value[:, :, None]*(((p+j)%2 == 0)/(p+j+1))
        real *= 1/(j+1)
        real *= z.real
        imag *= 1j*z.imag/(j+1)
        if j >= 8 and max(abs(real).max(), abs(imag).max()) < 1e-17:
            break
    else:
        raise ValueError("unresolved moment series")
    return weights*(.5**p)/weights[:, :, :1]


def moment_cycle(*, thermal, length_m, modes, edges, pump, frequency_Hz, incident_W, peak_W,
                 bath_K, steps, tolerance_K, phases, order, degree):
    """Use layer-mean optical indices and iterate depth moments of absorption.

    degree=None uses exact uniform deposition, otherwise retain moments
    through this degree. Temperatures are means in each strip and layer.
    No fixed-point or spatial/temporal truncation bound is implied.
    """
    return _iterate(thermal=thermal, length_m=length_m, modes=modes, edges=edges, pump=pump,
                    frequency_Hz=frequency_Hz, incident_W=incident_W, peak_W=peak_W, bath_K=bath_K,
                    steps=steps, tolerance_K=tolerance_K, phases=phases, order=order, degree=degree)


def _iterate(*, thermal, length_m, modes, edges, pump, frequency_Hz, incident_W, peak_W,
             bath_K, steps, tolerance_K, phases, order, degree, offset=None, start=None):
    import numpy as np
    dc, ac = map(np.asarray, (incident_W, peak_W))
    if (not all(a.ndim == 1 and a.size and a.dtype.kind in "fiu" and np.isfinite(a).all()
                for a in (dc, ac)) or dc.shape != ac.shape or np.any(dc < abs(ac.astype(float)))
            or not all(type(i) is int and i > 0 for i in (order, phases, steps)) or phases <= 2*order
            or type(modes) is not int or modes < 0 or not _finite(bath_K)
            or (degree is not None and (type(degree) is not int or degree < 0))
            or not all(_finite(v) and v > 0 for v in (tolerance_K, frequency_Hz))
            or not np.isclose(thermal["cap"]["thickness_m"], pump["thickness_nm"]*1e-9, rtol=1e-12, atol=0)):
        raise ValueError("check powers, strip dimensions, common thickness and Fourier settings")
    basis = _segments(edges, len(dc), modes)
    n = thermal["count"]
    temp = np.full((phases, len(dc), n), float(bath_K))
    pump_jacobian(**pump, temperature_K=temp[0, 0])
    if start is not None:
        temp = bath_K+np.fft.irfft(start, n=phases, axis=0, norm="forward")
    kernels = [_kernel(thermal, length_m, list(range(modes+1)), j*frequency_Hz) for j in range(order+1)]
    light = dc+ac*np.cos(np.arange(phases)[:, None]*2*np.pi/phases)
    drive = (1.+(np.arange(modes+1) != 0))[:, None]*basis
    lo, hi = pump["valid_K"]
    for i in range(steps):
        flat = temp.reshape(-1, n)
        absorption = _absorption(pump, flat).reshape(temp.shape)
        if not np.isfinite(absorption).all() or absorption.min() < 0 or absorption.sum(axis=2).max() > 1:
            return dict(status="unresolved_absorption")
        powers = (light[:, :, None]*absorption)[..., None]
        if degree is not None:
            powers = powers*_profile(pump, flat, degree).reshape(temp.shape+(degree+1,))
        q = np.fft.rfft(powers, axis=0, norm="forward")[:order+1]
        source = (drive @ q.reshape(order+1, len(dc), -1)).reshape(order+1, modes+1, n, -1)
        values = []
        for kernel, p in zip(kernels, source):
            if degree is None:
                values.append(np.array([(p[:, :, 0]*row[0]).sum(axis=1) for row in kernel[-1]]))
            else:
                v = _evaluate(kernel, p)
                values.append(np.vstack((v["temperature_K"].T, v["support_W"])))
        result = np.asarray(values)
        rise = (result[:, :-1] @ basis).transpose(0, 2, 1)
        if offset is not None:
            rise += offset
        new = bath_K+np.fft.irfft(rise, n=phases, axis=0, norm="forward")
        residual = float(abs(new-temp).max())
        info = dict(steps=i+1, residual_K=residual)
        if not lo <= new.min() <= new.max() <= hi:
            return dict(info, status="unresolved_range")
        previous = temp
        temp = new
        if residual <= tolerance_K:
            break
    else:
        return dict(info, status="unresolved")
    base, spread = bath_K+rise[0].real, 2*abs(rise[1:]).sum(axis=0)
    if (base-spread).min() < lo or (base+spread).max() > hi:
        return dict(info, status="unresolved_range")
    return dict(info, status="computed", input_K=previous, moments_W=q, temperature_rise_K=rise,
                cosine_K=result[:, :-1], support_W=result[:, -1])


def cycle_tail(*, thermal, length_m, frequency_Hz, edges, modes, moments_W):
    """Truncation of the depth Taylor kernel for fixed nonnegative sampled sources.

    Accept the retained moments of moment_cycle with finite degree.
    Assumes instantaneously nonnegative dissipation uniform laterally
    per segment and a normalized time DFT. Excludes feedback changes,
    temporal alias, lateral tails, moment input errors and roundoff.
    """
    import numpy as np
    q = np.asarray(moments_W)
    if (q.ndim != 4 or not q.size or q.shape[2] != thermal["count"]
            or q.dtype.kind not in "fiuc" or not np.isfinite(q).all() or np.any(q[0].imag)
            or type(modes) is not int or modes < 0 or q.shape[3] < 2
            or not all(_finite(v) and v > 0 for v in (length_m, frequency_Hz))):
        raise ValueError("check retained depth moments, geometry, mode count and frequency")
    basis = _segments(edges, q.shape[1], modes)
    drive = (1.+(np.arange(modes+1) != 0))[:, None]*basis
    dc = q[0, :, :, 0].real
    # Each temporal coefficient of the depth density is dominated by
    # its DC. The integrated absolute modal density is therefore at
    # most the sum of the DC watts times absolute segment projections.
    if np.any(abs(q) > dc[None, :, :, None]*(.5**np.arange(q.shape[3]))):
        raise ValueError("moments inconsistent with nonnegative periodic source")
    variation = abs(drive) @ dc
    source = (drive @ q.reshape(len(q), q.shape[1], -1)).reshape(len(q), modes+1, q.shape[2], -1)
    temp, flux = [], []
    for j, p in enumerate(source):
        kernel = _kernel(thermal, length_m, list(range(modes+1)), j*frequency_Hz)
        v = _evaluate(kernel, p, variation)
        temp.append(v["temperature_tail_K"].T)
        flux.append(v["support_tail_W"])
    temp, flux = np.asarray(temp), np.asarray(flux)
    time = np.where(np.arange(len(q)) == 0, 1., 2.)
    if not np.isfinite(temp).all() or not np.isfinite(flux).all():
        raise ValueError("unresolved depth remainder")
    return dict(temperature_K=temp, support_W=flux, variation_W=variation,
                point_K=time @ temp.sum(axis=2),
                strip_K=np.einsum("f,fjm,ms->sj", time, temp, abs(basis)))
