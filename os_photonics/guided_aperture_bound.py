"""Propagate full lateral feedback bounds to complex aperture sidebands."""
from .film_loads import _finite
from .guided_lateral import strip_opd, strip_bands, _project
from .guided_smooth import smooth_bound
from .guided_sideband_bound import _probe_disk, _tail


def _motion(thermal, length_m, frequency_Hz, modes, power_W, edges, mechanics):
    """Bound OPD from source RMS error and discarded prescribed modes."""
    import numpy as np
    from .guided_patch import _transfer

    h, k, c = (thermal[key] for key in ("height_m", "conductivity_W_mK", "capacity_J_m3K"))
    E, nu, density, damping, alpha = (mechanics[key] for key in (
        "E_Pa", "nu", "density_kg_m3", "mass_per_s", "alpha_per_K"))
    mu = E/(2*(1+nu))
    axial = 2*mu*(1-nu)/(1-2*nu)
    scale = 2*h*h*abs(alpha)*(1+nu)/((1-nu)*k*thermal["area_m2"])
    q = np.asarray(power_W)
    w = np.arange(len(q))[:, None]*2*np.pi*frequency_Hz
    lateral = (np.arange(modes+1)*np.pi/length_m)**2
    a = h*np.sqrt(lateral+1j*w*c/k)
    b = h*np.sqrt((mu*lateral+density*(-w*w+1j*w*damping))/axial)
    retained = scale*abs(_transfer(a, b)[0]).max()
    temporal = _tail(thermal, frequency_Hz*len(q), **mechanics)
    # Beyond the first omitted lateral order, Re b increases with
    # lateral wavenumber. Use the evanescent bound only if available.
    cutoff = (modes+1)*np.pi/length_m
    margin = mu*cutoff**2-density*w[-1, 0]**2
    if margin <= 0:
        return None
    spatial = scale/((h*cutoff)**2*np.tanh(h*np.sqrt(margin/axial)))
    norm = (abs(q)**2/np.diff(edges)[None, :, None]).sum(axis=1)
    rms = np.sqrt(norm[0]+2*norm[1:].sum(axis=0)).sum()
    return float(max(retained, temporal, spatial)), float(spatial*rms)


def aperture_bound(*, coating, mechanics, samples, midpoints, orders, strip, analytic_K, **settings):
    """Bound signed total and motion-only coefficients on full and split apertures.

    settings supplies smooth_bound arguments including normalized edges.
    The normalized aperture average uses +1 everywhere or +1 on the left
    and -1 on the right. All error estimates exclude floating point error.
    """
    import numpy as np
    if (type(midpoints) is not int or midpoints <= 0 or midpoints % 2
            or not all(_finite(x) and x > 0 for x in (analytic_K, strip, mechanics["mass_per_s"]))):
        raise ValueError("need even midpoint count, positive strip, analytic radius and mass damping")
    test = smooth_bound(**settings)
    if test["status"] != "local":
        return dict(status="unresolved_feedback", feedback=test)
    keys = ("thermal", "length_m", "frequency_Hz", "modes", "power_W", "edges")
    shared = {k: settings[k] for k in keys}
    result = strip_bands(**shared, bath_K=settings["bath_K"], coating=coating, samples=samples,
                         orders=orders, midpoints=midpoints, mechanics=mechanics)
    lo, hi = test["tube_K"]
    if result["status"] != "computed" or not coating["valid_K"][0] <= lo <= hi <= coating["valid_K"][1]:
        return dict(status="unresolved_probe_range")
    motion = _motion(**shared, mechanics=mechanics)
    if motion is None:
        return dict(status="unresolved_motion")
    q = np.asarray(shared["power_W"])
    h = np.arange(len(q))
    factor = np.where(h == 0, 1., 2.)
    k = np.pi*np.arange(shared["modes"]+1)
    wave = 2*np.pi*1e9/coating["wavelength_nm"]
    path = wave*strip_opd(**shared, cosine=True, **mechanics)
    _, project = _project(shared["thermal"], shared["length_m"], q.shape[1], shared["modes"],
                          (h*settings["frequency_Hz"]).tolist(), shared["edges"])
    coeff = project(q)
    center = np.full(q.shape[2], (lo+hi)/2)
    radius = np.full(q.shape[2], (hi-lo)/2)
    # Analytic continuation from a real temperature to a complex time.
    # Each +/- h term differs by at most the sum of the two radial shifts.
    spread = 2*np.sinh(h*strip) @ abs(coeff).sum(axis=2)
    phase = 2*np.sinh(h*strip) @ abs(path).sum(axis=1)
    try:
        slope = _probe_disk(coating, center, radius).g.upper().sum()
        curvature = _probe_disk(coating, center, radius+analytic_K).g.upper().sum()/analytic_K
        reflection = _probe_disk(coating, center, radius+spread).v.upper()
    except ArithmeticError:
        return dict(status="unresolved_disk")
    # Bounds in normalized x. Cauchy applied to the directional
    # derivative gives curvature in any unit infinity-norm direction.
    dt = max(factor @ (abs(coeff) @ k))
    ddt = max(factor @ (abs(coeff) @ (k*k)))
    dp = factor @ (abs(path) @ k)
    ddp = factor @ (abs(path) @ (k*k))
    amp = min(2., factor @ abs(path).sum(axis=1))
    index = slope*test["error_K"]*np.array([1., amp])
    motion_error = wave*motion[0]*sum(test["rms_W"])
    tail = wave*motion[1]
    second = np.array([1., amp])*(curvature*dt**2+slope*ddt)+2*dp*slope*dt+dp**2+ddp
    midpoint = second/(24*midpoints**2)
    alias = 2*reflection*np.exp(phase-(samples-np.abs(orders))*strip)/(-np.expm1(-samples*strip))
    alias = np.array([alias, alias*(1+np.exp(-phase))])
    error = (index+motion_error+tail+midpoint)[:, None]+alias
    if not np.isfinite(error).all():
        return dict(status="unresolved_bound")
    weights = np.array([np.ones(midpoints), np.repeat([1., -1.], midpoints//2)])/midpoints
    values = np.array([weights @ result[key].T for key in ("total", "change")])
    return dict(status="bounded", field=values, error=error, index=index, motion=motion_error,
                path_tail=tail, midpoint=midpoint, alias=alias, feedback=test)
