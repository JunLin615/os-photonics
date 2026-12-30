"""Local finite-cycle bounds with an exact depth profile of electrical loss."""
from .guided_moment_cycle import cycle_tail, moment_cycle
from .guided_moment_transfer import _kernel
from .guided_lateral import _segments
from .guided_residual import _Disk, _Jet


def _density_slope(pump, temperature, radius, analytic=False):
    """Integral of the absolute loss-density derivative row sum in each cell."""
    import numpy as np
    count = temperature.shape[-1]
    dn = complex(pump["dn_dK"], pump["dk_dK"])
    index = complex(*pump["n"])+dn*(temperature-pump["reference_K"])
    step = 2*np.pi*pump["thickness_nm"]/(count*pump["wavelength_nm"])
    half = _Jet(_Disk(.5))
    e, h = _Jet(_Disk(1.)), _Jet(_Disk(pump["substrate_n"]))
    basis = dn*np.eye(count)
    waves = []
    for j in reversed(range(count)):
        n = _Jet(_Disk(index[:, j:j+1], abs(dn)*radius), _Disk(basis[j]))
        p = _Jet(_Disk(1j*step))*n
        a = half*(e+h*n.inverse())*(-(p*half)).exponential()
        b = half*(e+-(h*n.inverse()))*(p*half).exponential()
        waves.append((n, a, b))
        left, right = (-p).exponential(), p.exponential()
        c, s = half*(left+right), half*(left+-right)
        e, h = c*e+s*n.inverse()*h, c*h+s*n*e
    inverse = (half*(e+h)).inverse()
    rows, intensity = [], []
    for n, a, b in reversed(waves):
        a, b = a*inverse, b*inverse
        nr = n.v.c.real+abs(dn.real)*radius
        ni = n.v.c.imag+abs(dn.imag)*radius
        scale = np.exp(.5*step*(n.v.c.imag+abs(dn)*radius if analytic else ni))
        field = scale*(a.v.upper()+b.v.upper())
        grad = scale*(a.g.upper()+b.g.upper()).sum(axis=1, keepdims=True)+field*.5*step*abs(dn)
        slope = (nr*abs(dn.imag)+ni*abs(dn.real))*field**2+2*nr*ni*field*grad
        rows.append(2*step*slope[:, 0])
        intensity.append(2*step*(nr*ni*field**2)[:, 0])
    if analytic:
        return np.array(rows).T, np.array(intensity).T
    return np.array(rows).T


def _gain_kernel(spec, degree=4):
    """Envelope of finite cyclic heat response to arbitrary signed depth profiles."""
    import numpy as np
    thermal = spec["thermal"]
    n = thermal["count"]
    m = spec["modes"]
    strips = len(spec["edges"])-1
    basis = _segments(spec["edges"], strips, m)
    pairs = np.einsum("mi,mj,m->mij", basis, basis, 1.+(np.arange(m+1) != 0)).reshape(m+1, -1)
    kernels = [_kernel(thermal, spec["length_m"], list(range(m+1)), j*spec["frequency_Hz"])
               for j in range(spec["order"]+1)]
    args = np.array([k[0] for k in kernels])
    rem = np.array([k[1] for k in kernels])
    average = np.array([k[2] for k in kernels])
    mean, diff, jump = np.array([k[3][:-1] for k in kernels]).transpose(2, 0, 1, 4, 3)
    def absolute_response(coeff):
        sampled = np.fft.irfft(coeff @ pairs, n=spec["phases"], axis=0)
        return abs(sampled).sum(axis=0)
    # Sum absolute polynomial terms over phases after the inverse DFT.
    # Omitted terms use absolute modal weights before synthesis.
    result = absolute_response(mean-jump*(rem/average)[:, None, None, :])
    for start, coeff in ((1, diff), (2, jump)):
        value = coeff/average[:, None, None, :]*(.5 if start == 1 else .125)
        while start <= degree:
            result += absolute_response(value)
            value *= (.5*args[:, None, None, :])**2/((start+1)*(start+2))
            start += 2
        ratio = (.5*abs(args))**2/((start+1)*(start+2))
        while ratio.max() >= .8:
            result += absolute_response(value)
            value *= (.5*args[:, None, None, :])**2/((start+1)*(start+2))
            start += 2
            ratio = (.5*abs(args))**2/((start+1)*(start+2))
        tail = abs(value)/(1-ratio)[:, None, None, :]
        result += (tail[0]+2*tail[1:].sum(axis=0)) @ abs(pairs)
    return result.reshape(n, n, strips, strips).transpose(2, 0, 3, 1)


def moment_feedback(*, radius_K, modal_errors=False, **spec):
    """Test a local ball about the last input temperature samples.

    The target uses exact absorption depth in every strip and layer.
    Spatial and temporal grids otherwise remain as in moment_cycle.
    """
    import numpy as np
    from .film_loads import _finite
    if not _finite(radius_K) or radius_K <= 0 or spec["degree"] is None or spec["degree"] < 1:
        raise ValueError("need a positive radius and at least one depth moment beyond DC")
    row = moment_cycle(**spec)
    if row["status"] != "computed":
        return row
    t = row["input_K"]
    lo, hi = spec["pump"]["valid_K"]
    if t.min()-radius_K < lo or t.max()+radius_K > hi:
        return dict(status="unresolved_range")
    keys = ("thermal", "length_m", "frequency_Hz", "edges", "modes")
    bounds = cycle_tail(**{k: spec[k] for k in keys}, moments_W=row["moments_W"])
    kernel = _gain_kernel(spec)
    try:
        slopes = _density_slope(spec["pump"], t.reshape(-1, t.shape[2]), radius_K).reshape(t.shape)
    except ArithmeticError:
        return dict(status="unresolved_disk")
    light = np.asarray(spec["incident_W"])+np.asarray(spec["peak_W"])*np.cos(
        np.arange(len(t))[:, None]*2*np.pi/len(t))
    source = (light[:, :, None]*slopes).max(axis=0)
    gain = float(np.einsum("iajb,jb->ia", kernel, source).max())
    residual = float(row["residual_K"]+bounds["strip_K"].max())
    if not np.isfinite([gain, residual]).all():
        return dict(status="unresolved_numerical")
    ok = gain < 1 and residual <= (1-gain)*radius_K
    info = dict(gain=gain, residual_K=residual, iteration_K=row["residual_K"])
    if not ok:
        return dict(info, status="unresolved", error_K=None)
    error = residual/(1-gain)
    basis = _segments(spec["edges"], t.shape[1], spec["modes"])
    drive = (1.+(np.arange(len(basis)) != 0))[:, None]*abs(basis)
    # A nonnegative unit sheet transmits at most unit flux modulus.
    source_error = (drive @ source.sum(axis=1))*error
    support = bounds["support_W"]+source_error[None, :]
    if modal_errors:
        # Positive heat response at each spatial mode is bounded
        # by static diffusion without lateral losses in the coating.
        thermal = spec["thermal"]
        cap = thermal["cap"]
        k, h = thermal["conductivity_W_mK"], thermal["height_m"]
        from .guided_cap import tanhc
        wave = np.arange(len(basis))*np.pi/spec["length_m"]
        resistance = h/k*tanhc(h*wave)+cap["contact_m2K_W"]+cap["thickness_m"]/cap["conductivity_W_mK"]
        rise = resistance*source_error/thermal["area_m2"]
        info.update(temperature_error_K=bounds["temperature_K"]+rise[None, None, :],
                    support_mode_error_W=support, cycle=row)
    return dict(info, status="local", error_K=error, support_error_W=float(support.max()))
