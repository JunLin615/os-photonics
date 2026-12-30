"""Period closure of a conservative one-dimensional heat network."""
from .film_loads import _finite
from .guided_feedback import pump_jacobian


def heat_cycle(*, thermal, frequency_Hz, phases, subdivisions, support_cells):
    """Build a periodic sample-to-sample solver for linear power ramps.

    The returned callable maps [phase, optical cell] watts to optical
    cell mean temperature rises in K on the same time grid.
    """
    import numpy as np
    from scipy.linalg import eigh_tridiagonal

    n, film, area = thermal["count"], thermal["cap"], thermal["area_m2"]
    if (not all(type(i) is int and i > 0 for i in (n, phases, subdivisions, support_cells))
            or not all(_finite(v) and v > 0 for v in
                       (area, frequency_Hz, thermal["height_m"], thermal["conductivity_W_mK"],
                        thermal["capacity_J_m3K"], film["thickness_m"], film["conductivity_W_mK"],
                        film["capacity_J_m3K"]))
            or not _finite(film["contact_m2K_W"]) or film["contact_m2K_W"] < 0):
        raise ValueError("need positive material properties and grid counts, nonnegative contact")
    m = n*subdivisions
    df = film["thickness_m"]/m
    ds = thermal["height_m"]/support_cells
    resistance = np.repeat([df/film["conductivity_W_mK"], ds/thermal["conductivity_W_mK"]],
                           [m, support_cells])/area
    capacity = area*np.repeat([df*film["capacity_J_m3K"], ds*thermal["capacity_J_m3K"]],
                              [m, support_cells])
    links = (resistance[:-1]+resistance[1:])/2
    links[m-1] += film["contact_m2K_W"]/area
    conductance = 1/links
    diag = np.r_[0., conductance]+np.r_[conductance, 2/resistance[-1]]
    rates, vectors = eigh_tridiagonal(diag/capacity, -conductance/np.sqrt(capacity[1:]*capacity[:-1]))
    if min(rates) <= 0 or not np.isfinite(rates).all():
        raise ValueError("unresolved diffusion spectrum")
    modes = vectors[:m]/np.sqrt(capacity[:m, None])
    shape = modes.reshape(n, subdivisions, len(rates)).mean(axis=1)/np.sqrt(rates)
    x = rates/(phases*frequency_Hz)
    decay = np.exp(-x)
    total = -np.expm1(-x)
    end = np.where(x < 1e-4, x*(.5-x/6+x*x/24), 1-total/x)
    start = total-end
    weights = np.exp(-np.arange(phases-1, -1, -1)[:, None]*x)/(-np.expm1(-x*phases))

    def response(power_W):
        q = np.asarray(power_W)
        if q.shape != (phases, n) or q.dtype.kind not in "fiu" or not np.isfinite(q).all():
            raise ValueError("supply finite real watts by phase and optical cell")
        drive = q @ shape
        change = drive*start+np.roll(drive, -1, axis=0)*end
        state = np.empty_like(drive)
        state[0] = (weights*change).sum(axis=0)
        for i in range(phases-1):
            state[i+1] = decay*state[i]+change[i]
        rise = state @ shape.T
        if not np.isfinite(rise).all():
            raise ValueError("nonfinite thermal response")
        return rise
    return response


def _absorption(pump, temp):
    """Batched right-looking reflection and forward interface fluxes."""
    import numpy as np

    slope = complex(pump["dn_dK"], pump["dk_dK"])
    film = complex(*pump["n"])+slope*(temp-pump["reference_K"])
    phase = np.exp(2j*np.pi*pump["thickness_nm"]/(pump["wavelength_nm"]*film.shape[1])*film)
    n = np.pad(film, ((0, 0), (1, 1)), constant_values=(1., pump["substrate_n"]))
    ratios = []
    r = 0.
    for j in range(film.shape[1], -1, -1):
        f = (n[:, j]-n[:, j+1])/(n[:, j]+n[:, j+1])
        ratios.append(((1+f)/(1+f*r), r))
        if j:
            r = phase[:, j-1]**2*(f+r)/(1+f*r)
    flux, amplitude = [], 1.
    for j, (t, back) in enumerate(reversed(ratios)):
        amplitude = t*amplitude
        e = amplitude*(1+back)
        h = n[:, j+1]*amplitude*(1-back)
        flux.append((e*h.conj()).real)
        if j < film.shape[1]:
            amplitude *= phase[:, j]
    return -np.diff(np.array(flux).T, axis=1)


def time_cycle(*, pump, thermal, incident_W, peak_W, frequency_Hz, bath_K, steps, tolerance_K,
               phases, subdivisions, support_cells):
    """Iterate at phase nodes from the bath with exact period closure.

    Temperature range applies only at sampled cell means. No transient
    stability or unsampled material validity is implied.
    """
    import numpy as np

    if (not all(_finite(x) for x in (incident_W, peak_W, bath_K, tolerance_K))
            or tolerance_K <= 0 or incident_W < abs(peak_W)
            or type(steps) is not int or steps < 1 or type(phases) is not int or phases < 3
            or not np.isclose(thermal["cap"]["thickness_m"], pump["thickness_nm"]*1e-9, atol=0, rtol=1e-12)):
        raise ValueError("check incident power, common thickness and iteration settings")
    response = heat_cycle(thermal=thermal, frequency_Hz=frequency_Hz, phases=phases,
                          subdivisions=subdivisions, support_cells=support_cells)
    temp = np.full((phases, thermal["count"]), float(bath_K))
    pump_jacobian(**pump, temperature_K=temp[0])
    illumination = incident_W+peak_W*np.cos(2*np.pi*np.arange(phases)/phases)
    lo, hi = pump["valid_K"]
    for i in range(steps):
        absorption = _absorption(pump, temp)
        if not np.isfinite(absorption).all() or absorption.min() < 0 or absorption.sum(axis=1).max() > 1:
            return dict(status="unresolved_absorption")
        power = illumination[:, None]*absorption
        next_temp = bath_K+response(power)
        residual = float(abs(next_temp-temp).max())
        info = dict(steps=i+1, residual_K=residual)
        if not lo <= next_temp.min() <= next_temp.max() <= hi:
            return dict(info, status="unresolved_range")
        if residual <= tolerance_K:
            return dict(info, status="sampled", temperature_K=next_temp, power_W=power)
        temp = next_temp
    return dict(info, status="unresolved")
