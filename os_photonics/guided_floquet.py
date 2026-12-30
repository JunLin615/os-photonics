"""Thermal perturbations about a periodic finite-volume operating point."""
from .film_loads import _finite
from .guided_feedback import pump_jacobian
from .guided_free_heat import _mesh, _generator
from .guided_time import _absorption


def floquet(*, pump, thermal, bath_K, incident_W, peak_W, frequency_Hz, support_cells,
            phases, order, iterations, tolerance_K, steps, multiplier=1.):
    """Return the leading Floquet rate and one-period linear propagator.

    The incident drive peaks at phase zero. The perturbation evolves in
    capacity-scaled coordinates. multiplier alters only the differential
    heat source. No bound on omitted harmonics or integration error.
    """
    import numpy as np
    from scipy.linalg import expm
    if (not all(type(v) is int and v > 0 for v in (phases, order, iterations, steps))
            or phases <= 2*order or not _finite(multiplier)
            or not all(_finite(v) and v > 0 for v in (bath_K, incident_W, frequency_Hz, tolerance_K))
            or not _finite(peak_W) or not 0 <= peak_W <= incident_W
            or not np.isclose(thermal["cap"]["thickness_m"], pump["thickness_nm"]*1e-9,
                              rtol=1e-12, atol=0)):
        raise ValueError("check temporal grids, drive, thermal iteration and common film thickness")
    capacity, links = _mesh(thermal, support_cells)
    n, size = thermal["count"], len(capacity)
    pump_jacobian(**pump, temperature_K=[bath_K])
    lo, hi = pump["valid_K"]
    root = np.sqrt(capacity)
    generator = _generator(capacity, links, np.zeros((n, n)))
    # Harmonic temperature response to cell watts, including the support.
    omega = 2*np.pi*frequency_Hz*np.arange(order+1)
    matrix = 1j*omega[:, None, None]*np.eye(size)-generator
    rhs = np.eye(size, n)/root[:, None]
    transfer = np.linalg.solve(matrix, np.broadcast_to(rhs, (len(omega), size, n)))/root[None, :, None]
    light = incident_W+peak_W*np.cos(2*np.pi*np.arange(phases)/phases)
    rise = np.zeros((order+1, size), complex)
    weights = np.where(omega == 0, 1., 2.)
    for i in range(iterations):
        t = bath_K+np.fft.irfft(rise[:, :n], n=phases, axis=0, norm="forward")
        if t.min() < lo or t.max() > hi:
            return dict(status="unresolved_range")
        absorption = _absorption(pump, t)
        if not np.isfinite(absorption).all() or absorption.min() < 0:
            return dict(status="unresolved_absorption")
        power = np.fft.rfft(light[:, None]*absorption, axis=0, norm="forward")[:order+1]
        updated = (transfer @ power[..., None])[..., 0]
        if not np.isfinite(updated).all():
            return dict(status="unresolved_temperature")
        residual = max(weights @ abs(updated-rise))
        dc = bath_K+updated[0, :n].real
        spread = 2*abs(updated[1:, :n]).sum(axis=0)
        interval = (min(dc-spread), max(dc+spread))
        info = dict(iterations=i+1, residual_K=residual, temperature_interval_K=interval)
        if interval[0] < lo or interval[1] > hi:
            return dict(info, status="unresolved_range")
        rise = updated
        if residual <= tolerance_K:
            break
    else:
        return dict(info, status="unresolved_iteration")

    # Time-ordered exponential midpoint product, newest factor on left.
    period = np.eye(size)
    dt = 1./(steps*frequency_Hz)
    for j in range(steps):
        phase = 2*np.pi*(j+.5)/steps
        t = bath_K+np.real((weights*np.exp(1j*phase*np.arange(order+1))) @ rise[:, :n])
        if t.min() < lo or t.max() > hi:
            return dict(info, status="unresolved_range")
        _, jac = pump_jacobian(**pump, temperature_K=t)
        derivative = jac*(incident_W+peak_W*np.cos(phase))*multiplier
        period = expm(dt*_generator(capacity, links, derivative)) @ period
        if not np.isfinite(period).all():
            return dict(info, status="unresolved_propagation")
    values, vectors = np.linalg.eig(period)
    k = np.argmax(abs(values))
    lead, mode = values[k], vectors[:, k]
    if abs(lead) == 0 or not np.isfinite(values).all():
        return dict(info, status="unresolved_spectrum")
    defect = np.linalg.norm(period @ mode-lead*mode)/abs(lead)
    return dict(info, status="computed", leading=lead, rate_per_s=frequency_Hz*np.log(abs(lead)),
                relative_residual=defect, monodromy=period, mode_K=mode/root,
                initial_rise_K=np.real(weights @ rise), rise_fourier_K=rise)
