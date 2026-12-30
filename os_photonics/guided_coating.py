"""Small-signal coating return on a thermally modulated plane support."""
from math import pi

from .film_loads import _finite, _vector


def guided_coating(*, wavelength_nm, substrate_n, layers, reference_K, valid_K,
                   weights, temperature_K, temperature_peak_K, opd_m, opd_peak_m,
                   extension_m=None, extension_peak_m=None):
    """Return complex carrier and first field sidebands for normal vacuum incidence.

    Paths describe the support's reflected OPD including the factor two.
    The film back follows that surface. Expansion shifts the entrance
    plane toward -z. Temperature arrays are per site or [layer, site].
    Both thermal and mechanical phasors use Re(A exp(+i Omega t)).
    """
    import numpy as np

    if (not _finite(wavelength_nm) or wavelength_nm <= 0 or not _finite(substrate_n)
            or substrate_n <= 0 or not _finite(reference_K) or not _vector(valid_K, 2)
            or not 0 < valid_K[0] <= reference_K <= valid_K[1]
            or not isinstance(layers, (list, tuple))):
        raise ValueError("need positive optical parameters and a valid temperature range")
    w, temp, ac, path, motion = map(np.asarray, (weights, temperature_K, temperature_peak_K,
                                               opd_m, opd_peak_m))
    if (w.ndim != 1 or path.shape != w.shape or motion.shape != w.shape
            or temp.shape != ac.shape or temp.shape not in (w.shape, (len(layers), w.size))
            or any(x.dtype.kind not in "fiuc" or
                            not np.isfinite(x).all() for x in (w, temp, ac, path, motion))
            or any(np.iscomplexobj(x) for x in (w, temp, path)) or np.any(w < 0)
            or abs(w.sum()-1.) > 1e-12):
        raise ValueError("need matching samples and normalized probe weights")
    w, temp, path = (x.astype(float) for x in (w, temp, path))
    ac, motion = ac.astype(complex), motion.astype(complex)
    if np.any(temp-abs(ac) < valid_K[0]) or np.any(temp+abs(ac) > valid_K[1]):
        raise ValueError("peak temperature leaves the specified range")
    if temp.ndim == 1:
        temp = np.broadcast_to(temp, (len(layers), w.size))
        ac = np.broadcast_to(ac, temp.shape)
    if extension_m is None and extension_peak_m is None:
        extra, ripple = np.zeros_like(temp), np.zeros_like(ac)
    else:
        extra, ripple = np.asarray(extension_m), np.asarray(extension_peak_m)
        if (extra.shape != temp.shape or ripple.shape != temp.shape or extra.dtype.kind not in "fiu"
                or ripple.dtype.kind not in "fiuc" or not np.isfinite(extra).all()
                or not np.isfinite(ripple).all()):
            raise ValueError("supply static and peak extensions in metres for all layers and points")
    extension = np.zeros(w.size)
    expansion = np.zeros((2, w.size), complex)
    indices = [(1., 0.)]
    thickness = []
    for layer, dc, peak, shift, wave in zip(layers, temp, ac, extra, ripple):
        if (set(layer) != {"n", "dn_dK", "thickness_nm", "expansion_per_K"}
                or not all(map(_finite, layer.values())) or layer["thickness_nm"] <= 0
                or any(layer["n"]+layer["dn_dK"]*(t-reference_K) <= 0 or
                       1+layer["expansion_per_K"]*(t-reference_K) <= 0 for t in valid_K)):
            raise ValueError("need transparent layers with positive index and thickness throughout")
        delta = dc-reference_K
        variation = np.stack([peak, peak.conj()])
        slope = layer["dn_dK"]
        indices.append((layer["n"]+delta*slope, slope*variation))
        d = layer["thickness_nm"]*1e-9
        increment = d*layer["expansion_per_K"]
        change = increment*delta+shift
        modulation = increment*variation+np.stack([wave, wave.conj()])
        if np.any(d+change <= abs(modulation[0])):
            raise ValueError("nonpositive modulated thickness")
        extension += change
        expansion += modulation
        thickness.append((d+change, modulation))
    indices.append((substrate_n, 0.))
    k = 2*pi*1e9/wavelength_nm
    r, dr = 0j, 0j
    for j in reversed(range(len(layers)+1)):
        a, da = indices[j]
        b, db = indices[j+1]
        f = (a-b)/(a+b)
        df = 2*(da*b-a*db)/(a+b)**2
        denom = 1+f*r
        dr = (df*(1-r*r)+dr*(1-f*f))/denom**2
        r = (f+r)/denom
        if j:
            d, dd = thickness[j-1]
            p = np.exp(2j*k*a*d)
            dr = p*(dr+2j*k*(da*d+a*dd)*r)
            r = p*r
    phase = np.exp(1j*k*(path-2*extension))
    projected = w*phase

    optical = dr-2j*k*expansion*r

    def side(u, sign):
        mechanical = projected @ (1j*k*r*u)/2
        coating = projected @ optical[sign]/2
        return dict(support=complex(mechanical), coating=complex(coating),
                    total=complex(mechanical+coating))

    result = dict(carrier=complex(np.sum(projected*r)), positive=side(motion, 0),
                  negative=side(motion.conj(), 1))
    if not np.isfinite([result["carrier"], *result["positive"].values(),
                        *result["negative"].values()]).all():
        raise ValueError("nonfinite coating response")
    return result
