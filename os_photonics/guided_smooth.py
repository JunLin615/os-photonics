"""Periodic local lateral feedback with a continuous temperature center."""
from .film_loads import _finite
from .guided_feedback import thermal_matrix, pump_jacobian
from .guided_lateral import _project
from .guided_residual import _power_defect


def _tail(thermal, length_m, modes, density):
    """Uniform point tail in K for equivalent full-area watts per layer."""
    import numpy as np
    jumps = abs(np.diff(density, axis=1)).sum(axis=1).max(axis=1)
    cap = thermal["cap"]
    scale = thermal["count"]/(thermal["area_m2"]*cap["thickness_m"]*cap["conductivity_W_mK"])
    return float((jumps[0]+2*jumps[1:].sum())*scale*(length_m/modes)**2/np.pi**3)


def _spread(coeff, means, edges, intervals):
    """Bound deviations from each segment mean and the global temperature range."""
    import numpy as np
    m = np.pi*np.arange(coeff.shape[2])
    factor = np.where(np.arange(len(coeff)) > 0, 2., 1.)
    curvature = (factor @ (abs(coeff) @ (m*m)))
    lower, upper, delta = np.inf, -np.inf, []
    for j, (a, b) in enumerate(zip(edges, edges[1:])):
        steps = int(np.ceil((b-a)*intervals))
        padding = curvature*((b-a)/steps)**2/8
        values = coeff @ np.cos(np.outer(m, np.linspace(a, b, steps+1)))
        spread = 2*abs(values[1:]).sum(axis=0)+padding[:, None]
        lower = min(lower, (values[0].real-spread).min())
        upper = max(upper, (values[0].real+spread).max())
        diff = abs(values-means[:, j, :, None])
        delta.append((diff[0]+2*diff[1:].sum(axis=0)).max(axis=1)+padding)
    return float(lower), float(upper), np.asarray(delta)


def _positive(thermal, length_m, modes, edges, intervals, density):
    """Uniform and spatially varying DC majorants of a nonnegative source."""
    import numpy as np
    top = thermal_matrix(**thermal, frequency_Hz=0.)[1].real
    flat = float(top @ density.max(axis=0))
    _, project = _project(thermal, length_m, len(density), modes, [0.], edges)
    coeff = project(density[None, :, :]*np.diff(edges)[None, :, None])[0].real
    m = np.pi*np.arange(modes+1)
    curvature = (abs(coeff) @ (m*m)).max()
    high = 0.
    for start in range(0, intervals+1, 256):
        x = np.arange(start, min(start+256, intervals+1))/intervals
        high = max(high, (coeff @ np.cos(np.outer(m, x))).max())
    tail = _tail(thermal, length_m, modes, density[None, :, :])
    return flat, float(high+tail+curvature/(8*intervals**2))


def smooth_bound(*, source_profile=False, thermal, length_m, frequency_Hz, modes, power_W, edges, pump, incident_W,
                 peak_W, bath_K, radius_K, phases, pump_strip, intervals):
    """Test the continuous x model using a finite smooth cosine expansion.

    power_W is absorbed watts by nonnegative temporal order, segment and
    optical layer. The returned two comparisons use uniform and spatial
    majorants of the same nonlinear defect. Excludes floating point error.
    """
    import numpy as np
    q, dc, ac = map(np.asarray, (power_W, incident_W, peak_W))
    if (q.ndim != 3 or not q.size or q.shape[2] != thermal["count"]
            or q.dtype.kind not in "fiuc" or not np.isfinite(q).all() or np.any(q[0].imag)
            or not all(a.shape == (q.shape[1],) and a.dtype.kind in "fiu" and np.isfinite(a).all()
                       for a in (dc, ac)) or np.any(dc < abs(ac.astype(float)))
            or type(phases) is not int or phases <= 2*(len(q)-1)
            or not all(type(i) is int and i > 0 for i in (modes, intervals))
            or not all(_finite(x) and x > 0 for x in (frequency_Hz, radius_K, pump_strip))
            or edges is None or not _finite(bath_K)
            or not np.isclose(thermal["cap"]["thickness_m"], pump["thickness_nm"]*1e-9, atol=0, rtol=1e-12)):
        raise ValueError("check Fourier powers, strip drive, thermal parameters and grid sizes")
    pump_jacobian(**pump, temperature_K=np.full(q.shape[2], pump["reference_K"]))
    basis, project = _project(thermal, length_m, q.shape[1], modes,
                              [j*frequency_Hz for j in range(len(q))], edges)
    edges = np.asarray(edges, float)
    widths = np.diff(edges)
    coeff = project(q)
    means = (coeff @ basis).transpose(0, 2, 1)
    low, high, delta = _spread(coeff, means, edges, intervals)
    lower, upper = bath_K+low-radius_K, bath_K+high+radius_K
    tail = _tail(thermal, length_m, modes, q/widths[None, :, None])
    info = dict(tube_K=[lower, upper], point_tail_K=tail, variation_K=float(delta.max()))
    if not pump["valid_K"][0] <= lower <= upper <= pump["valid_K"][1]:
        return dict(info, status="unresolved_range")
    defects, slopes = [], []
    for j, width in enumerate(widths):
        v = _power_defect(pump, means[:, j], q[:, j]/width, bath_K, dc[j]/width, ac[j]/width,
                          phases, radius_K+delta[j], pump_strip, True)
        if v["status"] != "bounded":
            return dict(info, status=v["status"], segment=j)
        defects.append(v["power_error_W"])
        slopes.append(v["row_sum_W_K"])
    derivatives = np.asarray(slopes)
    extra = derivatives*delta.max(axis=1)[:, None]
    if not np.isfinite([derivatives, extra, defects]).all():
        return dict(info, status="unresolved_disk")

    def apply(source):
        return _positive(thermal, length_m, modes, edges, intervals, source)
    gain = apply(derivatives)
    mean = apply(np.asarray(defects))
    variation = apply(extra)
    if not np.isfinite([gain, mean, variation]).all() or not np.isfinite(tail):
        return dict(info, status="unresolved_bound")
    for j, key in enumerate(("uniform", "spatial")):
        residual = tail+mean[j]+variation[j]
        ok = gain[j] < 1 and residual <= (1-gain[j])*radius_K
        info[key] = dict(status="local" if ok else "unresolved", gain=gain[j],
                         mean_K=mean[j], variation_K=variation[j], residual_K=residual,
                         error_K=residual/(1-gain[j]) if ok else None)
    accepted = [info[k]["error_K"] for k in ("uniform", "spatial") if info[k]["status"] == "local"]
    if not accepted:
        return dict(info, status="unresolved")
    error = min(accepted)
    power = np.asarray(defects)+extra+error*derivatives
    rms = np.sqrt(widths @ (power**2))
    if source_profile:
        info["source_profile_W"] = power
    return dict(info, status="local", error_K=error, rms_W=rms.tolist())
