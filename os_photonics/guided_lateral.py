"""Strip-averaged nonlinear heating with lateral and depth diffusion."""
from .film_loads import _finite
from .guided_cap import cap_response
from .guided_feedback import thermal_matrix, pump_jacobian
from .guided_time import _absorption


def strip_response(*, thermal, length_m, strips, modes, frequencies_Hz):
    """Return complex K/W arrays [frequency, strip, cell, source strip, source cell].

    length_m is the x span. Each equal strip is uniform along y across
    the remaining width area_m2/length_m. modes is the inclusive maximum
    insulated cosine order. Powers are total watts in each source cell.
    """
    import numpy as np
    if (not _finite(length_m) or length_m <= 0 or type(strips) is not int or strips < 1
            or type(modes) is not int or modes < 0 or not isinstance(frequencies_Hz, (list, tuple))
            or not frequencies_Hz or not all(_finite(f) and f >= 0 for f in frequencies_Hz)):
        raise ValueError("check strip dimensions, cosine orders and frequencies")
    thermal_matrix(**thermal, frequency_Hz=0.)
    n = thermal["count"]
    m = np.arange(modes+1)
    basis = np.cos(np.outer(m, (np.arange(strips)+.5)*np.pi/strips))*np.sinc(m[:, None]/(2*strips))
    basis[(m != 0) & (m % strips == 0)] = 0.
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
    pairs = np.einsum("mi,mj,m->mij", basis, basis, (1.+(m != 0))/thermal["area_m2"])
    result = transfer @ pairs.reshape(modes+1, -1)
    return result.reshape(len(w), n, n, strips, strips).transpose(0, 3, 1, 4, 2)


def lateral_cycle(*, pump, thermal, length_m, incident_W, peak_W, frequency_Hz, bath_K,
                  modes, order, phases, steps, tolerance_K, independent=False):
    """Iterate piecewise uniform strip absorption at fixed thickness.

    incident_W and peak_W hold DC and cosine amplitudes in watts per
    strip. Temperature and absorbed power series use exp(+i m Omega t)
    without doubling. independent omits lateral diffusion between strips.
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
    g = strip_response(thermal=thermal, length_m=length_m, strips=strips,
                       modes=0 if independent else modes, frequencies_Hz=frequencies)
    if independent:
        g *= strips*np.eye(strips)[None, :, None, :, None]
    g = np.ascontiguousarray(g.reshape(order+1, strips*n, strips*n))
    temp = np.full((phases, strips, n), float(bath_K))
    pump_jacobian(**pump, temperature_K=temp[0, 0])
    light = dc+ac*np.cos(np.arange(phases)[:, None]*2*np.pi/phases)
    lo, hi = pump["valid_K"]
    for i in range(steps):
        absorption = _absorption(pump, temp.reshape(-1, n)).reshape(temp.shape)
        if not np.isfinite(absorption).all() or absorption.min() < 0 or absorption.sum(axis=2).max() > 1:
            return dict(status="unresolved_absorption")
        q = np.fft.rfft(light[:, :, None]*absorption, axis=0, norm="forward")[:order+1]
        rise = (g @ q.reshape(order+1, -1, 1)).reshape(q.shape)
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
    return dict(info, status="computed", power_W=q, temperature_rise_K=rise, interval_K=interval)
