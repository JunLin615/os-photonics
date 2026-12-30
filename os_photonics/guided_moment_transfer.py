"""Thermal response to depth moments of signed harmonic deposition."""
from .film_loads import _finite
from .guided_feedback import thermal_matrix
from .guided_cap import cap_response


def moment_response(*, thermal, length_m, modes, frequency_Hz, moments_W, variation_W=None):
    """Propagate centered power moments by a finite Taylor expansion.

    moments_W[mode,layer,degree] uses full-face equivalent watts,
    normalized depth measured from each layer midpoint in units of
    layer thickness. The mode list contains actual cosine indices.
    Each row is independent. Returned layer means and support flux
    have units K and equivalent W. Optional variation_W bounds the
    layer-integrated absolute deposition and enables Taylor tail bounds.
    """
    import numpy as np
    p = np.asarray(moments_W)
    count = thermal["count"]
    if (p.ndim != 3 or not p.size or p.shape[:2] != (len(modes), count)
            or p.dtype.kind not in "fiuc" or not np.isfinite(p).all()
            or any(type(m) is not int or m < 0 for m in modes)
            or not _finite(length_m) or length_m <= 0
            or not _finite(frequency_Hz) or frequency_Hz < 0):
        raise ValueError("check centered moments, cosine indices, length and frequency")
    kernel = _kernel(thermal, length_m, modes, frequency_Hz)
    return _evaluate(kernel, p, variation_W)


def _evaluate(kernel, p, variation_W=None):
    import numpy as np
    u, rem, average, rows = kernel
    # Integrate W = Wmid + B*sinh(u*y)/u + C*(cosh(u*y)-1)/u².
    odd = np.zeros_like(p[:, :, 0], complex)
    even = odd.copy()
    for j in reversed(range(1, p.shape[-1])):
        # Horner from the top degree down in steps of two.
        term = (u*u/((j+1)*(j+2)))[:, None]
        if j % 2:
            odd = p[:, :, j]+term*odd
        else:
            even = p[:, :, j]+term*even
    even *= .5
    zeroth = p[:, :, 0]
    def integrate(mean, diff, jump):
        return (zeroth*mean+(odd*diff+(even-rem[:, None]*zeroth)*jump)/average[:, None]).sum(axis=1)

    if variation_W is not None:
        total = np.asarray(variation_W)
        if (total.shape != zeroth.shape or total.dtype.kind not in "fiu" or not np.isfinite(total).all()
                or np.any(abs(p) > total[:, :, None]*(.5**np.arange(p.shape[2])))):
            raise ValueError("check per-layer total variation bound against moments")

        def tail(start):
            # y in [-1/2, 1/2]. Odd terms start at y, even at y²/2.
            term = np.full(len(u), .5 if start == 1 else .125)
            while start < p.shape[2]:
                term *= (.5*abs(u))**2/((start+1)*(start+2))
                start += 2
            # At short spatial periods the first omitted ratio may
            # exceed unity. Accumulate up to a decreasing geometric tail.
            rest = 0.
            ratio = (.5*abs(u))**2/((start+1)*(start+2))
            while max(ratio) >= .8:
                rest = rest+term
                term *= ratio
                start += 2
                ratio = (.5*abs(u))**2/((start+1)*(start+2))
            return rest+term/(1-ratio)
        r1, r2 = tail(1), tail(2)
        def remainder(diff, jump):
            term = abs(diff)*r1[:, None]+abs(jump)*r2[:, None]
            return (term*total).sum(axis=1)/abs(average)
    values = np.array([integrate(*row) for row in rows])
    if not np.isfinite(values).all():
        raise ValueError("nonfinite moment response")
    out = dict(temperature_K=values[:-1].T, support_W=values[-1])
    if variation_W is not None:
        bounds = np.array([remainder(diff, jump) for mean, diff, jump in rows])
        out.update(temperature_tail_K=bounds[:-1].T, support_tail_W=bounds[-1])
    return out


def _kernel(thermal, length_m, modes, frequency_Hz):
    import numpy as np
    count = thermal["count"]
    thermal_matrix(**thermal, frequency_Hz=frequency_Hz)
    w = 2*np.pi*frequency_Hz
    area, h, k, c = (thermal[key] for key in ("area_m2", "height_m", "conductivity_W_mK", "capacity_J_m3K"))
    cap = thermal["cap"]
    d = cap["thickness_m"]/count
    lateral = (np.pi*np.asarray(modes)/length_m)**2
    a = h*np.sqrt(lateral+1j*w*c/k)
    u = d*np.sqrt(lateral+1j*w*cap["capacity_J_m3K"]/cap["conductivity_W_mK"])
    if max(abs(u)) > 16:
        raise ValueError("resolve cell diffusion length before a centered Taylor expansion")
    v = np.where(abs(u) < .01, 1., u)
    half = np.sinh(v/2)/(v/2)
    rem = np.where(abs(u) < .01, 1/24+u*u/1920+u**4/322560, (half-1)/(v*v))
    average = 1+rem*u*u
    rows, flux = [], []
    for unit in np.eye(count):
        response = cap_response(**cap, support_argument=a, support_resistance=h/k,
                                lateral_per_m2=lateral, omega=w, slices=count, source_fractions=unit.tolist())
        mean = np.array(list(response["slices_m2K_W"]))/area
        # Reciprocity: a unit source in the target layer produces
        # the adjoint profile throughout the entire film.
        jump = mean*u*u-unit[:, None]*d/(area*cap["conductivity_W_mK"])
        right = np.cumsum(jump, axis=0)
        left = np.pad(right[:-1], ((1, 0), (0, 0)))
        # W(1/2)-W(-1/2) from the endpoint slopes.
        diff = (right+left)*np.tanh(v/2)/v
        diff = np.where(abs(u) < .01, (right+left)*(.5-u*u/24+u**4/240), diff)
        rows.append((mean.T, diff.T, jump.T))
        flux.append(response["flux_ratio"])
    mean = np.array(flux).T
    # For the support flux the sheet kernel is proportional to
    # cosh(u*(layer_index+1/2+y)), with zero derivative at the front.
    diff = mean*u[:, None]*np.tanh(u[:, None]*(np.arange(count)+.5))
    rows.append((mean, diff, mean*(u*u)[:, None]))
    return u, rem, average, rows
