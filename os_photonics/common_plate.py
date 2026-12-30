"""Coherent local plate responses with one shared substrate depth in nm."""
from math import comb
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
    values = np.empty(len(z))
    for start in range(0,len(z),128):
        block = slice(start,start+128)
        values[block] = (1/abs(1-z[block]*loop)**2)@mass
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
    ep, es = target.get("spatial_error",0.), 0.
    signal, cs = np.zeros_like(h), 0.
    for channel in others:
        y, c = response(channel,h)
        es += channel.get("spatial_error",0.)
        signal += y
        cs += c
    if not (0 <= ep < np.inf and 0 <= es < np.inf):
        raise ValueError("invalid channel integration error")
    if not np.all(pump+signal > 0):
        raise ValueError("no detected signal")
    share = pump/(pump+signal)
    err = np.diff(h)**2/8
    # Ratio of two affine interpolants is monotone or constant.
    # Bound its perturbation using a lower bound on total counts.
    floor = np.minimum((pump+signal)[:-1], (pump+signal)[1:])-(cp+cs)*err-ep-es
    if not np.all(floor > 0):
        return dict(status="unresolved", reason="refine thickness panels")
    radius = np.maximum(cp*err+ep,cs*err+es)/floor
    node_radius = max(ep,es)/(pump+signal-ep-es)
    low = np.maximum(0,np.minimum(share[:-1],share[1:])-radius)
    high = np.minimum(1,np.maximum(share[:-1],share[1:])+radius)
    return dict(status="bounded", minimum=[float(low.min()),float(min(1,(share+node_radius).min()))],
                maximum=[float(max(0,(share-node_radius).max())),float(high.max())], depths_nm=h, share=share,
                lower=low, upper=high, within=high <= ceiling, above=low > ceiling)


def gaussian_strip(*, wavelength_nm, angle_deg, polarization, substrate_n, indices,
                   nominal_nm, slope_nm_mm, x_mm, centers_mm, radius_mm, weights, panels, order):
    """Local channel for a linear coating and incoherent 1/e² Gaussian strips.

    weights include transverse capture and detector factors before the x cut.
    """
    a,b = x_mm
    d, slope, centers, powers = (np.asarray(v,float) for v in
                                (nominal_nm,slope_nm_mm,centers_mm,weights))
    if (not -np.inf < a < b < np.inf or not 0 < radius_mm < np.inf
            or d.shape != (len(indices),) or slope.shape != d.shape
            or centers.ndim != 1 or not len(centers) or powers.shape != centers.shape
            or not np.isfinite(centers).all() or not np.all(powers >= 0)
            or not np.all(d+np.minimum(a*slope,b*slope) >= 0)
            or type(order) is not int or order <= 0 or type(panels) is not int or panels <= 0):
        raise ValueError("invalid linear coating, Gaussian strip or quadrature")
    t,w = np.polynomial.legendre.leggauss(order)
    width = (b-a)/panels
    x = a+width*(np.arange(panels)[:,None]+(t+1)/2)
    peak = np.sqrt(2/np.pi)/radius_mm
    density = sum(p*peak*np.exp(-2*((x-c)/radius_mm)**2) for c,p in zip(centers,powers))
    output = channel(wavelength_nm=wavelength_nm, angle_deg=angle_deg, polarization=polarization,
                     substrate_n=substrate_n, indices=indices, thickness_nm=d+x.reshape(-1,1)*slope,
                     electron_weights=(density*w*(width/2)).ravel())
    # Power-normalized interfaces have norm exp(|log(y_next/y)|/2).
    # Real propagation preserves norm, including through the substrate.
    n = np.r_[1.,indices,substrate_n,1.]
    q = np.sqrt(n*n-np.sin(np.deg2rad(angle_deg))**2)
    y = q if polarization == "s" else n*n/q
    norm = np.exp(abs(np.diff(np.log(y))).sum()/2)
    speed = 2*np.pi/wavelength_nm*(q[1:-2]@abs(slope))
    radius = min(radius_mm, np.log1p(.9/norm)/speed) if speed else radius_mm
    if not radius > 0:
        raise ArithmeticError("unresolved analytic strip")
    # The inverse transmission amplitude moves by <= .9 on this disk.
    cap = 100*peak*powers.sum()*np.exp(2*(radius/radius_mm)**2)
    error = (b-a)*cap*(width/radius)**(2*order)/((2*order+1)*comb(2*order,order)**2)
    if not np.isfinite(error) or (powers.sum() > 0 and error <= 0):
        raise ArithmeticError("unresolved spatial quadrature")
    return dict(output, spatial_error=error, analytic_radius_mm=radius)
