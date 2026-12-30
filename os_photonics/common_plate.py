"""Coherent local plate responses with one shared substrate depth in nm."""
import numpy as np


def channel(*, wavelength_nm, angle_deg, polarization, substrate_n, indices, thickness_nm,
            electron_weights):
    """Prepare a lossless stack illuminated from air with a bare exit into air.

    Rows correspond to incoherent spatial samples. Supply incident power
    times wavelength times quantum efficiency as electron_weights.
    """
    n = np.asarray(indices, float)
    d = np.asarray(thickness_nm, float)
    w = np.asarray(electron_weights, float)
    if (not 0 <= angle_deg < 90 or not 0 < wavelength_nm < np.inf or polarization not in ("s","p")
            or n.ndim != 1 or w.ndim != 1 or not len(w) or d.shape != (len(w),len(n))
            or not np.all((w >= 0) & (w < np.inf)) or not np.all((d >= 0) & (d < np.inf))):
        raise ValueError("expected angle, wavelength, ordered layers and weighted footprint")
    sine = np.sin(np.deg2rad(angle_deg))
    media = np.r_[1.,n,substrate_n]
    if not np.all((media > sine) & (media < np.inf)):
        raise ValueError("need propagating channels throughout")
    q = np.sqrt(media**2-sine**2)
    y = q if polarization == "s" else media**2/q
    # Reflection seen from the substrate, building from the air side.
    reflection = np.zeros(len(w), complex)
    for i in range(len(n)+1):
        r = (y[i+1]-y[i])/(y[i+1]+y[i])
        reflection = (r+reflection)/(1+r*reflection)
        if i < len(n):
            reflection *= np.exp(4j*np.pi*q[i+1]*d[:,i]/wavelength_nm)
    back = (y[-1]-y[0])/(y[-1]+y[0])
    loop = reflection*back
    mass = w*(1-abs(reflection)**2)*(1-back**2)
    rate = 4*np.pi*q[-1]/wavelength_nm
    if (not np.all(abs(loop) < 1) or not np.all((mass >= 0) & (mass < np.inf))
            or not 0 < rate < np.inf):
        raise ArithmeticError("unresolved local response")
    return dict(loop=loop, mass=mass, rate=rate)


def response(channel, depths_nm):
    """Return weighted sum and a uniform absolute second derivative bound."""
    loop, mass, rate = (channel[k] for k in ("loop", "mass", "rate"))
    z = np.exp(1j*rate*np.asarray(depths_nm)[:,None])
    values = (1/abs(1-z*loop)**2)@mass
    # D=|1-loop exp(i rate h)|² has |D'| <= 2 rate |loop|.
    r = abs(loop)
    floor = (1-r)**2
    curvature = rate**2*((2*r/floor**2+8*r*r/floor**3)@mass)
    if not np.isfinite(values).all() or not np.isfinite(curvature):
        raise ArithmeticError("unresolved plate response")
    return values, curvature


def scan(*, target, others, thickness_nm, panels, ceiling):
    """Enclose the primary electron share over the common thickness interval."""
    a, b = thickness_nm
    if not (0 <= a < b < np.inf and type(panels) is int and panels > 0 and 0 <= ceiling <= 1):
        raise ValueError("invalid depth, panel count or ceiling")
    h = np.linspace(a,b,panels+1)
    if np.any(np.diff(h) <= 0):
        raise ArithmeticError("unresolved panel width")
    pump, cp = response(target,h)
    signal, cs = np.zeros_like(h), 0.
    for channel in others:
        y, c = response(channel,h)
        signal += y
        cs += c
    if not np.all(pump+signal > 0):
        raise ValueError("no detected signal")
    share = pump/(pump+signal)
    err = np.diff(h)**2/8
    # Ratio of two affine interpolants is monotone or constant.
    # Bound its perturbation using a lower bound on total counts.
    floor = np.minimum((pump+signal)[:-1], (pump+signal)[1:])-(cp+cs)*err
    if not np.all(floor > 0):
        return dict(status="unresolved", reason="refine thickness panels")
    radius = max(cp,cs)*err/floor
    low = np.maximum(0,np.minimum(share[:-1],share[1:])-radius)
    high = np.minimum(1,np.maximum(share[:-1],share[1:])+radius)
    return dict(status="bounded", minimum=[float(low.min()),float(share.min())],
                maximum=[float(share.max()),float(high.max())], depths_nm=h, share=share,
                lower=low, upper=high, within=high <= ceiling, above=low > ceiling)
