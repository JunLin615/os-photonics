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
    info = dict(temperature_K=temperature, cycle_K=float(factor @ temperature))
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
