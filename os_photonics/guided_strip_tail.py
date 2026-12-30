"""All omitted lateral cosine orders for prescribed strip heating."""
from .film_loads import _finite
from .guided_feedback import thermal_matrix


def strip_tail(*, thermal, length_m, frequency_Hz, modes, power_W, E_Pa, nu,
               density_kg_m3, mass_per_s, alpha_per_K):
    """Bound spatial truncation of all mean cell temperatures and strip OPDs.

    Hold the supplied finite Fourier series fixed. A missing path bound
    indicates that the first omitted lateral wave may not be evanescent.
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
    h, k, area = (thermal[key] for key in ("height_m", "conductivity_W_mK", "area_m2"))
    film = thermal["cap"]
    d, kf = film["thickness_m"], film["conductivity_W_mK"]
    harmonics, n, cells = q.shape
    # Both the source jumps and the strip test involve periodic sine
    # factors after the common n/(pi*m) has been taken out.
    stride = 2*n
    m = modes+np.arange(1, stride+1, dtype=float)
    wave = m*np.pi/length_m
    sine = np.sin(np.outer(m % stride, np.arange(n+1))*np.pi/n)
    sine[:, -1] = 0.
    sine[m % n == 0] = 0.
    jumps = -np.diff(q.astype(complex), axis=1)
    source = abs(np.einsum("mi,fij->fmj", sine[:, 1:-1], jumps))
    test = abs(np.diff(sine, axis=1)).max(axis=1)
    coefficient = 2*(n/np.pi)**2*test/area

    def power_sum(p):
        # First term plus a decreasing integral along the residue class.
        return (1+m/(stride*(p-1)))/m**p

    # For a unit sheet use the static support at lateral wavenumber
    # wave and drop nonnegative lateral losses inside the film. Also
    # compare with the maximum volumetric density divided by kf*wave^2.
    resistance = 1/(k*wave)+film["contact_m2K_W"]+d/kf
    sheet = source.sum(axis=2)*resistance*power_sum(2)
    volume = source.max(axis=2)*cells/(d*kf)*(length_m/np.pi)**2*power_sum(4)
    temperature = np.minimum(sheet, volume) @ coefficient
    factor = np.where(np.arange(harmonics) == 0, 1., 2.)
    if not np.isfinite(factor @ temperature):
        raise ValueError("nonfinite temperature tail")
    # For point temperature along x remove the strip averaging factor.
    point = (source.max(axis=2)*cells/(d*kf)*(length_m/np.pi)**2*power_sum(3)).sum(axis=1)
    point *= 2*n/(np.pi*area)
    if not np.isfinite(factor @ point):
        raise ValueError("nonfinite point tail")
    info = dict(temperature_K=temperature, cycle_K=float(factor @ temperature),
                point_cycle_K=float(factor @ point))
    mu = E_Pa/(2*(1+nu))
    axial = 2*mu*(1-nu)/(1-2*nu)
    omega = 2*np.pi*frequency_Hz*np.arange(harmonics)
    margin = mu-density_kg_m3*(omega/wave[0])**2
    if np.any(margin <= 0):
        return dict(info, opd_m=None, cycle_m=None)
    beta = np.sqrt(margin/axial)[:, None]
    a = h*wave
    decay = np.expm1(-2*a)*np.expm1(-2*beta*a)
    overlap = 4*(length_m/(np.pi*h))**2/((1+beta)*decay)
    scale = 2*h*h*abs(alpha_per_K)*(1+nu)/((1-nu)*k)
    path = scale*((source.sum(axis=2)*overlap*power_sum(4)) @ coefficient)
    if not np.isfinite(factor @ path):
        raise ValueError("nonfinite motion tail")
    return dict(info, opd_m=path, cycle_m=float(factor @ path))


def lateral_bound(*, thermal, length_m, frequency_Hz, modes, power_W, mechanics, pump,
                  incident_W, peak_W, bath_K, radius_K, phases, pump_strip, continuous=None, integral=False):
    """Test local periodic feedback in the strip-mean model with untruncated diffusion.

    The temperature center uses 'modes' lateral orders and the supplied
    Fourier powers. The path diagnostic only applies to fixed sources.
    continuous with modes, subdivisions and phases replaces strip-mean
    thermal feedback by local feedback at every x, retaining layer means.
    """
    import numpy as np
    from .guided_feedback import pump_jacobian
    from .guided_lateral import strip_response
    from .guided_residual import _power_defect

    tails = strip_tail(thermal=thermal, length_m=length_m, frequency_Hz=frequency_Hz,
                       modes=modes, power_W=power_W, **mechanics)
    q = np.asarray(power_W, complex)
    count, strips, cells = q.shape
    dc, ac = map(np.asarray, (incident_W, peak_W))
    if (type(integral) is not bool
            or not all(a.shape == (strips,) and a.dtype.kind in "fiu" and np.isfinite(a).all() for a in (dc, ac))
            or np.any(dc < abs(ac.astype(float))) or type(phases) is not int or phases <= 2*(count-1)
            or not _finite(bath_K) or not all(_finite(x) and x > 0 for x in (radius_K, pump_strip))
            or not np.isclose(thermal["cap"]["thickness_m"], pump["thickness_nm"]*1e-9, atol=0, rtol=1e-12)):
        raise ValueError("check strip drive, thickness, sample count, temperature radius and analytic strip")
    pump_jacobian(**pump, temperature_K=np.full(cells, pump["reference_K"]))
    g = strip_response(thermal=thermal, length_m=length_m, strips=strips, modes=modes,
                       frequencies_Hz=[j*frequency_Hz for j in range(count)])
    t = np.einsum("fiajb,fjb->fia", g, q)
    center, width = bath_K+t[0].real, 2*abs(t[1:]).sum(axis=0)+radius_K
    interval = [float((center-width).min()), float((center+width).max())]
    info = dict(tube_K=interval, spatial_K=tails["cycle_K"], fixed_path_tail_m=tails["cycle_m"])
    if continuous is not None:
        if set(continuous) != {"modes", "subdivisions", "phases"}:
            raise ValueError("supply lateral modes, subdivisions and phases")
        variation = strip_variation(thermal=thermal, length_m=length_m, frequency_Hz=frequency_Hz,
                                    power_W=q, mean_modes=modes, mechanics=mechanics, bath_K=bath_K,
                                    **continuous)
        # A continuous temperature has a single value at each edge.
        # Its distance to at least one adjacent constant is >= half the jump.
        samples = np.fft.irfft(t, n=phases, axis=0, norm="forward")
        lower = float(abs(np.diff(samples, axis=1)).max(initial=0.)/2)
        info.update(spatial_K=float(variation["max_deviation_K"][1]),
                    continuity_floor_K=lower)
        if lower > radius_K:
            return dict(info, status="excluded_radius")
    if interval[0] < pump["valid_K"][0] or interval[1] > pump["valid_K"][1]:
        return dict(info, status="unresolved_range")
    rows = []
    for j in range(strips):
        v = _power_defect(pump, t[:, j], q[:, j], bath_K, float(dc[j]), float(ac[j]),
                          phases, radius_K, pump_strip, integral)
        if v["status"] != "bounded":
            return dict(info, status=v["status"], strip=j)
        rows.append(v)
    # Majorize each optical layer by a uniform source at the largest
    # strip density. The positive full heat operator preserves this order.
    top = thermal_matrix(**thermal, frequency_Hz=0.)[1].real
    def full(key):
        return float(strips*(top @ np.max([v[key] for v in rows], axis=0)))
    gain, temporal = full("row_sum_W_K"), full("power_error_W")
    residual = temporal+info["spatial_K"]
    if not np.isfinite([gain, residual]).all():
        return dict(info, status="unresolved_disk")
    ok = gain < 1 and residual <= (1-gain)*radius_K
    return dict(info, status="local" if ok else "unresolved", gain=gain, pump_defect_K=temporal,
                residual_K=residual, error_K=residual/(1-gain) if ok else None)


def strip_variation(*, thermal, length_m, frequency_Hz, power_W, mechanics, modes,
                    mean_modes, subdivisions, phases, bath_K):
    """Enclose layer temperatures along x relative to truncated strip means.

    The reference is the mean computed with mean_modes on the same
    source. Test both sides of each strip boundary independently.
    """
    import numpy as np
    from .guided_lateral import _strip_modes

    tail = strip_tail(thermal=thermal, length_m=length_m, frequency_Hz=frequency_Hz,
                      power_W=power_W, modes=modes, **mechanics)["point_cycle_K"]
    q = np.asarray(power_W, complex)
    count, n, cells = q.shape
    if (type(mean_modes) is not int or not 0 <= mean_modes <= modes
            or type(subdivisions) is not int or subdivisions < 1
            or type(phases) is not int or phases <= 2*(count-1) or not _finite(bath_K)):
        raise ValueError("check mean cutoff, space and time sampling and bath")
    freq = [j*frequency_Hz for j in range(count)]
    m, basis, transfer = _strip_modes(thermal, length_m, n, modes, freq)
    source = np.einsum("mi,fij->fmj", basis, q)
    coeff = np.einsum("fabm,fmb->fam", transfer, source)*(1.+(m != 0))/thermal["area_m2"]
    end = mean_modes+1
    mean = coeff[:, :, :end] @ basis[:end]
    harmonic = np.arange(count)
    factor = np.where(harmonic == 0, 1., 2.)
    dx = 1/(subdivisions*n)
    space = np.max(factor @ (abs(coeff) @ ((np.pi*m)**2)))*dx**2/8
    time = (factor*harmonic**2)*(2*np.pi/phases)**2/8

    def sample(a):
        return np.fft.irfft(a, n=phases, axis=0, norm="forward")
    limits, gaps = [], []
    for i in range(n):
        x = (i+np.arange(subdivisions+1)/subdivisions)/n
        points = coeff @ np.cos(np.outer(np.pi*m, x))
        difference = points-mean[:, :, i:i+1]
        observed = float(abs(sample(difference)).max())
        allowance = space+tail+np.max(np.einsum("f,fij->ij", time, abs(difference)))
        gaps.append([max(0., observed-tail), observed+allowance])
        value = bath_K+sample(points)
        margin = space+tail+np.max(np.einsum("f,fij->ij", time, abs(points)))
        limits.append([value.min()-margin, value.max()+margin])
    if not np.isfinite([limits, gaps]).all():
        raise ValueError("nonfinite strip range")
    return dict(strip_K=np.array(limits), interval_K=[min(a for a, b in limits), max(b for a, b in limits)],
                max_deviation_K=np.max(gaps, axis=0), point_tail_K=tail, space_K=space)
