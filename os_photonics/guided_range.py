"""Continuous temperature range of a finite, full-face harmonic heat source."""
from .film_loads import _finite, _vector
from .guided_cap import cap_response


def film_range(*, thermal, power_W, frequency_Hz, bath_K, valid_K, subdivisions, phases):
    """Bound film temperature over all depths and phases for given Fourier powers.

    Rows are DC and successive exp(+i m Omega t) coefficients, without
    doubling. Each column is watts uniformly distributed in an equal cell
    from the insulated face inward. Use the thermal_matrix support model.
    Excludes rounding, power model error and unspecified harmonics.
    """
    import numpy as np

    p = np.asarray(power_W)
    count = thermal["count"]
    area, h, k, c = (thermal[key] for key in
                     ("area_m2", "height_m", "conductivity_W_mK", "capacity_J_m3K"))
    cap = thermal["cap"]
    if (type(count) is not int or count < 1 or type(subdivisions) is not int or subdivisions < 1
            or type(phases) is not int or phases < 1 or not _finite(bath_K)
            or not all(_finite(v) and v > 0 for v in (frequency_Hz, area, h, k, c))
            or not _vector(valid_K, 2) or not 0 < valid_K[0] <= valid_K[1]
            or set(cap) != {"thickness_m", "conductivity_W_mK", "capacity_J_m3K", "contact_m2K_W"}
            or not _finite(cap["thickness_m"]) or cap["thickness_m"] <= 0
            or p.ndim != 2 or p.shape[1] != count or not p.size or phases <= 2*(len(p)-1)
            or p.dtype.kind not in "fiuc" or not np.isfinite(p).all() or np.any(p[0].imag)):
        raise ValueError("check thermal model, range, finite Fourier powers and sampling")
    p = p.astype(complex)
    d = cap["thickness_m"]
    kf, cf = cap["conductivity_W_mK"], cap["capacity_J_m3K"]
    z = np.linspace(0., d, count*subdivisions+1)
    modes = np.arange(len(p), dtype=float)
    omega = 2*np.pi*frequency_Hz*modes
    coefficients = []
    for w, row in zip(omega, p):
        # Reciprocity of the symmetric (not Hermitian) diffusion operator:
        # a sheet at the readout integrated over each generation cell.
        a = h*np.sqrt(1j*w*c/k)
        def value(depth):
            r = cap_response(**cap, support_argument=a, support_resistance=h/k,
                             lateral_per_m2=0., omega=float(w), slices=count,
                             source_depth_m=float(depth))
            return row @ list(r["slices_m2K_W"])/area
        coefficients.append([value(t) for t in z])
    t = np.asarray(coefficients)
    samples = bath_K+np.fft.irfft(t, n=phases, axis=0, norm="forward")

    # A positive heat impulse response bounds each |T_m(z)| by the
    # insulated-face DC response to the absolute source coefficients.
    cell = d/count
    resistance = h/k+cap["contact_m2K_W"]+(d-(np.arange(count)+.5)*cell)/kf
    dc_bound = abs(p) @ resistance/area
    factor = np.where(modes == 0, 1., 2.)
    curvature = (cf*((factor*omega) @ dc_bound)+(factor @ abs(p))/(area*cell))/kf
    dz = float(np.max(curvature)*(cell/subdivisions)**2/8)
    da = float(np.max((factor*modes**2) @ abs(t))*(2*np.pi/phases)**2/8)
    lower, upper = float(samples.min()), float(samples.max())
    lo, hi = lower-(dz+da), upper+(dz+da)
    if not np.isfinite([lo, hi]).all():
        raise ValueError("nonfinite thermal range")
    status = "unresolved"
    if valid_K[0] <= lo and hi <= valid_K[1]:
        status = "inside"
    elif lower < valid_K[0] or upper > valid_K[1]:
        status = "outside"
    return dict(status=status, interval_K=[lo, hi], sampled_K=[lower, upper],
                depth_margin_K=dz, phase_margin_K=da, depth_m=z, rise_K=t)
