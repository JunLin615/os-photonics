"""Finite-amplitude periodic photothermal feedback at normal incidence."""
from .film_loads import _finite
from .guided_feedback import pump_jacobian


def _grid(degree):
    import numpy as np
    j = np.arange(degree+1)
    x = (1-np.cos(np.pi*j/degree))/2
    weights = (-1.)**j
    weights[[0, -1]] *= .5
    d = (weights[None, :]/weights[:, None])/(x[:, None]-x[None, :]+np.eye(len(x)))
    d -= np.diag(d.sum(axis=1))
    # Map nodal values to coefficients of T_m(1-2x).
    transform = np.linalg.inv(np.cos(np.pi*np.outer(j, j)/degree))
    integral = np.zeros(len(x))
    integral[::2] = 1/(1-j[::2]**2)
    return d, transform, integral @ transform


def _thermal(thermal, omega, d):
    import numpy as np
    n = len(d)
    film, area = thermal["cap"], thermal["area_m2"]
    height, k = thermal["height_m"], thermal["conductivity_W_mK"]
    capacity = area*film["thickness_m"]*film["capacity_J_m3K"]
    resistance = film["thickness_m"]/(area*film["conductivity_W_mK"])
    u = height*np.sqrt(1j*omega*thermal["capacity_J_m3K"]/k)
    factor = np.divide(np.tanh(u), u, out=np.ones_like(u), where=u != 0)
    rear = (film["contact_m2K_W"]+height*factor/k)/area
    # theta' = -R F, F' = source - i Omega C theta
    eye = np.eye(n)
    matrix = np.zeros((len(omega), 2*n, 2*n), complex)
    matrix[:, :n, :n] = matrix[:, n:, n:] = d
    matrix[:, :n, n:] = resistance*eye
    matrix[:, n:, :n] = 1j*omega[:, None, None]*capacity*eye
    rhs = np.vstack((0*eye, eye))
    matrix[:, n] = 0
    matrix[:, n, n] = 1
    rhs[n] = 0
    matrix[:, n-1] = 0
    matrix[:, n-1, n-1] = 1
    matrix[:, n-1, -1] = -rear
    return np.linalg.solve(matrix, np.broadcast_to(rhs, (len(omega), 2*n, n)))


def depth_cycle(*, pump, thermal, incident_W, peak_W, bath_K, frequency_Hz,
                degree, phases, order, steps, tolerance_K):
    """Iterate optical dissipation and a Chebyshev/Fourier heat solution.

    Return arrays from DC through order, positive frequencies as peak
    phasors in exp(+i j Omega t). The temperature range encloses the
    truncated polynomial, without discretization or roundoff bounds.
    """
    return _iterate(pump=pump, thermal=thermal, incident_W=incident_W, peak_W=peak_W,
                    bath_K=bath_K, frequency_Hz=frequency_Hz, degree=degree, phases=phases,
                    order=order, steps=steps, tolerance_K=tolerance_K, screen=None)


def _iterate(*, pump, thermal, incident_W, peak_W, bath_K, frequency_Hz,
             degree, phases, order, steps, tolerance_K, screen):
    import numpy as np
    film = thermal["cap"]
    if (not all(type(v) is int and v > 0 for v in (degree, phases, order, steps))
            or degree < 2 or phases <= 2*order
            or not all(_finite(v) and v > 0 for v in (incident_W, peak_W, bath_K, frequency_Hz,
                       tolerance_K, thermal["area_m2"], thermal["height_m"], film["thickness_m"]))
            or peak_W > incident_W
            or not all(_finite(v[k]) and v[k] > 0 for v in (thermal, film)
                       for k in ("conductivity_W_mK", "capacity_J_m3K"))
            or not _finite(film["contact_m2K_W"]) or film["contact_m2K_W"] < 0
            or not np.isclose(film["thickness_m"], pump["thickness_nm"]*1e-9, rtol=1e-12, atol=0)):
        raise ValueError("check grid, light, heat parameters and common film depth")
    pump_jacobian(**pump, temperature_K=[bath_K])
    d, transform, quad = _grid(degree)
    omega = 2*np.pi*frequency_Hz*np.arange(order+1)
    transfer = _thermal(thermal, omega, d)
    b = 2*np.pi*pump["thickness_nm"]/pump["wavelength_nm"]
    slope = complex(pump["dn_dK"], pump["dk_dK"])
    lo, hi = pump["valid_K"]
    rear = pump["substrate_n"]
    power = incident_W+peak_W*np.cos(2*np.pi*np.arange(phases)/phases)
    n = degree+1
    drive = np.zeros((phases, n, 1), complex)
    drive[:, 0] = 2j*b
    rise = np.zeros((order+1, n), complex)
    factors = np.where(omega == 0, 1., 2.)

    def harmonics(data):
        return np.fft.rfft(data, axis=0, norm="forward")[:order+1]

    def envelope(values):
        return factors @ abs(values @ transform.T).sum(axis=1)

    for i in range(steps):
        t = bath_K+np.fft.irfft(rise, n=phases, axis=0, norm="forward")
        if t.min() < lo or t.max() > hi:
            return dict(status="unresolved_range")
        index = complex(*pump["n"])+slope*(t-pump["reference_K"])
        wave = d @ d+((b*index)**2)[:, :, None]*np.eye(n)
        wave[:, 0] = d[0]
        wave[:, 0, 0] += 1j*b
        wave[:, -1] = d[-1]
        wave[:, -1, -1] -= 1j*b*rear
        e = np.linalg.solve(wave, drive)[:, :, 0]
        loss = harmonics(power[:, None]*b*(index**2).imag*abs(e)**2)
        fields = (transfer @ loss[..., None])[..., 0]
        updated = fields[:, :n]
        residual = envelope(updated-rise)
        # Bound all phases and all depths of the retained interpolant.
        coeff = updated @ transform.T
        center = coeff[0, 0].real
        coeff[0, 0] = 0.
        radius = factors @ abs(coeff).sum(axis=1)
        interval = (bath_K+center-radius, bath_K+center+radius)
        info = dict(iterations=i+1, residual_K=residual, temperature_interval_K=interval)
        if not np.isfinite(fields).all():
            return dict(status="unresolved_numerical")
        if screen is None:
            outside = interval[0] < lo or interval[1] > hi
        else:
            outside, detail = screen(updated, bath_K, lo, hi)
            info.update(detail)
        if outside:
            return dict(info, status="unresolved_range", rejected_rise_fourier_K=updated)
        rise = updated
        if residual <= tolerance_K:
            break
    else:
        return dict(info, status="unresolved_iteration")
    absorbed = loss @ quad
    support = fields[:, -1]
    capacity = thermal["area_m2"]*film["thickness_m"]*film["capacity_J_m3K"]
    stored = 1j*omega*capacity*(rise @ quad)
    flux = harmonics(power*(1-abs(e[:, 0]-1)**2-rear*abs(e[:, -1])**2))
    top = factors*rise[:, 0]
    top[0] += bath_K
    return dict(info, status="computed", rise_fourier_K=rise, top_K=top, absorbed_W=factors*absorbed,
                support_W=factors*support, optical_defect_W=factors*(absorbed-flux),
                thermal_defect_W=factors*(absorbed-support-stored))
