"""All-order periodic diffusion with layer-mean, segment-mean optical indices."""
from .guided_moment_feedback import _density_slope
from .guided_moment_cycle import _profile
from .guided_lateral import _segments
from .guided_moment_transfer import _kernel, _evaluate
from .guided_time import _absorption
from .guided_feedback import thermal_matrix
from .film_loads import _finite


def _residual(spec, t, modes, profiles=None):
    import numpy as np
    n = spec["thermal"]["count"]
    samples = spec["phases"]
    temp = spec["bath_K"]+np.fft.irfft(t, n=samples, axis=0, norm="forward")
    profile = _profile(spec["pump"], temp.reshape(-1, n), spec["degree"])
    loss = _absorption(spec["pump"], temp.reshape(-1, n)).reshape(temp.shape)
    if loss.min() < 0 or not np.isfinite(loss).all():
        raise ValueError("unresolved pump loss")
    light = np.asarray(spec["incident_W"])+np.asarray(spec["peak_W"])*np.cos(
        np.arange(samples)[:, None]*2*np.pi/samples)
    powers = (light[:, :, None]*loss)[..., None]*profile.reshape(temp.shape+(-1,))
    q = np.fft.rfft(powers, axis=0, norm="forward")[:len(t)]
    basis = _segments(spec["edges"], t.shape[1], modes)
    drive = (1.+(np.arange(modes+1) != 0))[:, None]*basis
    variation = abs(drive) @ q[0, :, :, 0].real
    depths, differences = [], []
    for j, layer in enumerate(q):
        kernel = _kernel(spec["thermal"], spec["length_m"], list(range(modes+1)), j*spec["frequency_Hz"])
        source = (drive @ layer.reshape(len(basis.T), -1)).reshape(modes+1, n, -1)
        v = _evaluate(kernel, source, variation)
        if profiles is not None:
            profiles.append(v)
        depths.append(abs(basis.T) @ v["temperature_tail_K"])
        differences.append(basis.T @ v["temperature_K"]-t[j])
    factor = np.where(np.arange(len(t)) == 0, 1., 2.)
    return np.einsum("f,fij->ij", factor, depths), np.asarray(differences)


def _density_bounds(spec, t, sigma):
    """Analytic disk bounds on level and internal jumps of the volume source."""
    import numpy as np
    h = np.arange(1, len(t))
    bath = spec["bath_K"]
    width = np.diff(spec["edges"])
    dc, ac = (np.asarray(spec[k])/width for k in ("incident_W", "peak_W"))
    light = dc+np.cosh(sigma)*abs(ac)
    center = bath+t[0].real
    spread = np.einsum("f,fij->ij", 2*np.cosh(h*sigma), abs(t[1:]))
    _, level = _density_slope(spec["pump"], center, spread.max(axis=1, keepdims=True), True)
    # Compare adjacent temperatures along a common complex segment.
    mid = (center[1:]+center[:-1])/2
    radius = np.maximum(spread[:-1], spread[1:])+abs(np.diff(center, axis=0))/2
    slope, maximum = _density_slope(spec["pump"], mid, radius.max(axis=1, keepdims=True), True)
    contrast = abs(np.diff(dc))+np.cosh(sigma)*abs(np.diff(ac))
    delta = abs(np.diff(center, axis=0))+np.einsum("f,fij->ij", 2*np.cosh(h*sigma),
                                                  abs(np.diff(t[1:], axis=1)))
    difference = np.minimum(light[:-1], light[1:])*delta.max(axis=1)
    jumps = (contrast[:, None]*maximum+difference[:, None]*slope).sum(axis=0)
    return (light[:, None]*level).max(axis=0), jumps.max()


def continuous_feedback(*, expansion, radius_K, strip, corrections=0, depth_degree=None,
                        return_center=False, **spec):
    """Test the moment_cycle center against full diffusion and exact depth loss.

    expansion sets the residual's spatial cutoff, strip the analytic
    half-width in time phase radians. Optical feedback retains segment
    and layer means. Corrections freeze the high-minus-low temperature
    map before repeating low-order iteration. depth_degree controls only
    the residual and high map. return_center includes the final series.
    No spatially local index or roundoff guarantee.
    """
    import numpy as np
    from .guided_moment_cycle import _iterate
    if (type(expansion) is not int or expansion < 1
            or not all(_finite(x) and x > 0 for x in (radius_K, strip))
            or type(spec["degree"]) is not int or spec["degree"] < 1):
        raise ValueError("need positive expansion, radius, time strip and nonzero degree")
    if depth_degree is None:
        depth_degree = spec["degree"]
    if type(corrections) is not int or corrections < 0 or type(depth_degree) is not int or depth_degree < 1:
        raise ValueError("need a nonnegative correction count and positive residual degree")
    row = _iterate(**spec)
    if row["status"] != "computed":
        return row
    t = row["temperature_rise_K"]
    history = []
    for j in range(corrections+1):
        depth, defect = _residual(dict(spec, degree=depth_degree), t, expansion)
        sample = abs(np.fft.irfft(defect, n=spec["phases"], axis=0, norm="forward")).max(axis=0)
        history.append(float(sample.max()))
        if j < corrections:
            _, coarse = _residual(spec, t, spec["modes"])
            row = _iterate(**spec, offset=defect-coarse, start=t)
            if row["status"] != "computed":
                return dict(row, defects_K=history)
            t = row["temperature_rise_K"]
    h = np.arange(len(t))
    center = spec["bath_K"]+t[0].real
    spread = 2*abs(t[1:]).sum(axis=0)+radius_K
    lo, hi = spec["pump"]["valid_K"]
    if (center-spread).min() < lo or (center+spread).max() > hi:
        return dict(status="unresolved_range")
    thermal = spec["thermal"]
    top = thermal_matrix(**thermal, frequency_Hz=0.)[1].real
    width = np.diff(spec["edges"])
    light = (np.asarray(spec["incident_W"])+abs(np.asarray(spec["peak_W"])))/width
    try:
        derivative = _density_slope(spec["pump"], center, spread.max(axis=1, keepdims=True))
        level, analytic = _density_bounds(spec, t, strip)
        _, real = _density_bounds(spec, t, 0.)
    except ArithmeticError:
        return dict(status="unresolved_disk")
    gain = float(top @ (light[:, None]*derivative).max(axis=0))
    # Account for all omitted coefficients and their aliases into the
    # retained band. Use positivity of the full, untruncated heat map.
    temporal = float(4*np.exp(-len(t)*strip)/(-np.expm1(-strip))*(top @ level))
    # Bound each retained sampled DFT coefficient by a sum over all
    # its true aliases, or by the real-axis variation, whichever is less.
    periods = spec["phases"]
    envelope = (np.exp(-strip*h)+np.exp(-strip*(periods-h)))/(-np.expm1(-periods*strip))
    variation = np.minimum(real, analytic*envelope)
    jumps = variation[0]+2*variation[1:].sum()
    cap = thermal["cap"]
    volume = thermal["area_m2"]*cap["thickness_m"]/thermal["count"]
    scale = 2*jumps*spec["length_m"]**2/(np.pi**3*volume*cap["conductivity_W_mK"])
    spatial = scale*np.minimum(1/(2*expansion**2), 2/(3*np.pi*width*expansion**3))
    difference = np.einsum("f,fij->ij", np.where(h == 0, 1., 2.), abs(defect))
    residual = float(temporal+np.max(depth+difference+spatial[:, None]))
    lower = max(0., float(np.max(sample-depth-spatial[:, None])-temporal))
    if not np.isfinite([residual, gain]).all():
        return dict(status="unresolved_bound")
    ok = gain < 1 and residual <= (1-gain)*radius_K
    status = "local" if ok else "unresolved"
    if lower > (1+gain)*radius_K:
        status = "excluded_radius"
    info = {}
    if return_center:
        info["temperature_rise_K"] = t
        if ok:
            source = (light[:, None]*derivative).max(axis=0)*residual/(1-gain)
            source += 4*np.exp(-len(t)*strip)/(-np.expm1(-strip))*level
            info.update(source_error_W=source, jump_W=jumps, temperature_scale_K=scale,
                        harmonic_scale_K=2*variation*spec["length_m"]**2/(np.pi**3*volume*cap["conductivity_W_mK"]))
    return dict(info, status=status, gain=gain, residual_K=residual, residual_floor_K=lower, defects_K=history,
                temporal_K=temporal, spatial_K=float(spatial.max()), depth_K=float(depth.max()),
                difference_K=float(difference.max()), error_K=residual/(1-gain) if ok else None)
