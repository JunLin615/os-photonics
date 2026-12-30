"""Periodic depth feedback by optical and thermal shooting."""
from .film_loads import _finite
from .guided_feedback import pump_jacobian


def _optical(index, b, rear):
    """Back-propagate a unit transmitted field, normalize, and sample flux."""
    import numpy as np
    z = -(b*index)**2
    n = len(z)//2
    dx = -1./n
    e = np.empty_like(z)
    v = np.empty_like(z)
    e[-1], v[-1] = 1., 1j*b*rear
    for j in range(2*n, 0, -2):
        a, p = v[j], z[j]*e[j]
        c, q = v[j]+dx*p/2, z[j-1]*(e[j]+dx*a/2)
        f, r = v[j]+dx*q/2, z[j-1]*(e[j]+dx*c/2)
        g, s = v[j]+dx*r, z[j-2]*(e[j]+dx*f)
        e[j-2] = e[j]+dx*(a+2*c+2*f+g)/6
        v[j-2] = v[j]+dx*(p+2*q+2*r+s)/6
        # Hermite midpoints for the thermal stages.
        e[j-1] = .5*(e[j]+e[j-2])+dx*(a-v[j-2])/8
        v[j-1] = .5*(v[j]+v[j-2])+dx*(p-z[j-2]*e[j-2])/8
    incoming = (e[0]+v[0]/(1j*b))/2
    return (e.conj()*v).imag/(b*abs(incoming)**2)


def _heat(thermal, omega, loss):
    """Shoot temperature and cumulative storage from an insulated front."""
    import numpy as np
    from .guided_cap import tanhc
    film, area = thermal["cap"], thermal["area_m2"]
    resistance = film["thickness_m"]/(area*film["conductivity_W_mK"])
    storage = 1j*omega*film["thickness_m"]*area*film["capacity_J_m3K"]
    height, k = thermal["height_m"], thermal["conductivity_W_mK"]
    u = height*np.sqrt(1j*omega*thermal["capacity_J_m3K"]/k)
    rear = (film["contact_m2K_W"]+height*tanhc(u)/k)/area
    n = len(loss)//2
    dx = 1./n
    t = np.zeros_like(loss[::2])
    stored = np.zeros_like(t)
    for j in range(n):
        a = resistance*(stored[j]-loss[2*j])
        p = storage*t[j]
        c = resistance*(stored[j]+dx*p/2-loss[2*j+1])
        q = storage*(t[j]+dx*a/2)
        f = resistance*(stored[j]+dx*q/2-loss[2*j+1])
        r = storage*(t[j]+dx*c/2)
        g = resistance*(stored[j]+dx*r-loss[2*j+2])
        s = storage*(t[j]+dx*f)
        t[j+1] = t[j]+dx*(a+2*c+2*f+g)/6
        stored[j+1] = stored[j]+dx*(p+2*q+2*r+s)/6
    # Add the homogeneous solution with unit front temperature.
    x = np.linspace(0., 1., n+1)[:, None]
    mu = np.sqrt(storage*resistance)
    column = np.cosh(x*mu)
    energy = mu*np.sinh(x*mu)/resistance
    flux = loss[::2]-stored
    front = (rear*flux[-1]-t[-1])/(column[-1]+rear*energy[-1])
    t += column*front
    flux -= energy*front
    slope = -dx*resistance*flux
    controls = np.stack([t[:-1], t[:-1]+slope[:-1]/3, t[1:]-slope[1:]/3, t[1:]])
    updated = np.empty_like(loss)
    updated[::2] = t
    updated[1::2] = (t[:-1]+t[1:])/2+(slope[:-1]-slope[1:])/8
    return updated, controls, flux[-1]


def cycle_shoot(*, pump, thermal, incident_W, peak_W, bath_K, frequency_Hz,
                steps, phases, order, iterations, tolerance_K):
    """Iterate RK4 shooting on a single absorbing film.

    steps sets depth intervals. Return mean and exp(+i j Omega t)
    peak phasors. The range test applies to each truncated Hermite
    interpolant. No continuum error or stability bound.
    """
    import numpy as np
    film = thermal["cap"]
    if (not all(type(v) is int and v > 0 for v in (steps, phases, order, iterations))
            or phases <= 2*order
            or not all(_finite(v) and v > 0 for v in (incident_W, peak_W, bath_K, frequency_Hz,
                       tolerance_K, thermal["area_m2"], thermal["height_m"], film["thickness_m"]))
            or peak_W > incident_W
            or not all(_finite(v[k]) and v[k] > 0 for v in (thermal, film)
                       for k in ("conductivity_W_mK", "capacity_J_m3K"))
            or not _finite(film["contact_m2K_W"]) or film["contact_m2K_W"] < 0
            or not np.isclose(film["thickness_m"], pump["thickness_nm"]*1e-9, rtol=1e-12, atol=0)):
        raise ValueError("check grid, light, heat parameters and common film depth")
    pump_jacobian(**pump, temperature_K=[bath_K])
    b = 2*np.pi*pump["thickness_nm"]/pump["wavelength_nm"]
    slope = complex(pump["dn_dK"], pump["dk_dK"])
    power = incident_W+peak_W*np.cos(2*np.pi*np.arange(phases)/phases)
    omega = 2*np.pi*frequency_Hz*np.arange(order+1)
    factors = np.where(omega == 0, 1., 2.)
    rise = np.zeros((2*steps+1, order+1), complex)
    lo, hi = pump["valid_K"]
    for i in range(iterations):
        temp = bath_K+np.fft.irfft(rise, n=phases, norm="forward")
        if temp.min() < lo or temp.max() > hi:
            return dict(status="unresolved_range")
        n = complex(*pump["n"])+slope*(temp-pump["reference_K"])
        flux = _optical(n, b, pump["substrate_n"])
        loss = np.fft.rfft(power*(flux[0]-flux), norm="forward")[:, :order+1]
        updated, controls, support = _heat(thermal, omega, loss)
        if not np.isfinite(controls).all() or not np.isfinite(support).all():
            return dict(status="unresolved_numerical")
        residual = max(abs(updated-rise) @ factors)
        dc = bath_K+controls[..., 0].real
        radius = 2*abs(controls[..., 1:]).sum(axis=-1)
        interval = ((dc-radius).min(), (dc+radius).max())
        info = dict(iterations=i+1, residual_K=residual, temperature_interval_K=interval)
        if interval[0] < lo or interval[1] > hi:
            return dict(info, status="unresolved_range")
        rise = updated
        if residual <= tolerance_K:
            top = factors*rise[0]
            top[0] += bath_K
            return dict(info, status="computed", top_K=top, absorbed_W=factors*loss[-1],
                        support_W=factors*support)
    return dict(info, status="unresolved_iteration")
