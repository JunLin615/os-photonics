"""Coherent readout with exact rectangular averages of the linear response."""

from .guided_coating import guided_coating
from .guided_patch import guided_patch
from .film_loads import _finite, _vector


def projected_return(*, patch, coating, probe_m, bath_K, heat_W, force_N, quadrature,
                     peak_fractions=None):
    """Return raw and corrected first sidebands for a thermally loaded film.

    patch supplies guided_patch inputs except probe, force and heat. Thermal
    slices match the optical layer thicknesses. Load pairs are DC and
    peak cosine. peak_fractions can override the depth distribution at
    the drive frequency only. The caller must check nonnegative generation
    and the unsampled temperature range.
    """
    import numpy as np

    if (not _vector(heat_W, 2) or not _vector(force_N, 2) or not _finite(bath_K)
            or type(quadrature) is not int or quadrature < 1
            or not isinstance(patch, dict) or not isinstance(coating, dict)
            or not isinstance(patch.get("thermal_cap"), dict)
            or not _finite(patch.get("frequency_Hz")) or patch["frequency_Hz"] <= 0):
        raise ValueError("supply positive frequency, thermal cap, DC and peak loads and quadrature")
    cap = patch["thermal_cap"]
    if "layers" in cap:
        thermal = cap["layers"]
        n = len(thermal)
    else:
        n = cap.get("slices")
        if type(n) is not int or n < 1:
            raise ValueError("need thermal slices")
        thermal = [dict(thickness_m=cap["thickness_m"]/n)]*n
    if (not n or len(coating["layers"]) != n or
            any(not _finite(o["thickness_nm"]) or not _finite(t["thickness_m"])
                or not np.isclose(o["thickness_nm"]*1e-9, t["thickness_m"], rtol=1e-12, atol=0)
                for o, t in zip(coating["layers"], thermal))):
        raise ValueError("match optical layers to thermal slices")

    if (patch.get("mechanical_cap") is not None
            and any(layer["expansion_per_K"] != 0 for layer in coating["layers"])):
        raise ValueError("bonded mechanical cap requires zero film thermal expansion")

    def field(i, **probe):
        args = dict(patch, frequency_Hz=i*patch["frequency_Hz"])
        if i and peak_fractions is not None:
            args["thermal_cap"] = dict(cap, source_fractions=peak_fractions)
        r = guided_patch(**args, heat_W=heat_W[i], force_N=force_N[i], **probe)
        temp = np.asarray(r["coating_slices_K"])
        return temp, np.asarray(r["joint"]), np.asarray(r.get("extensions_m", np.zeros_like(temp)))

    mean, motion, stretch = field(1, probe_m=probe_m)
    nodes, w = np.polynomial.legendre.leggauss(quadrature)
    xy = np.stack(np.meshgrid(*[a+(b-a)*(nodes+1)/2 for a, b in probe_m]), axis=-1)
    samples = xy.reshape(-1, 2).tolist()
    dc, path, static = field(0, sample_xy_m=samples)
    ac, peak, wave = field(1, sample_xy_m=samples)
    weights = np.outer(w, w).ravel()/4
    raw = guided_coating(**coating, weights=weights, temperature_K=bath_K+dc.real,
                         temperature_peak_K=ac, opd_m=path.real, opd_peak_m=peak,
                         extension_m=static.real, extension_peak_m=wave)
    # Constant carrier and transfer derivatives commute with spatial averaging.
    # Use one evaluation at the difference of the two linear functionals.
    delta = guided_coating(**coating, weights=[1.], temperature_K=np.full((n, 1), bath_K),
                           temperature_peak_K=(mean-ac @ weights)[:, None],
                           opd_m=[0.], opd_peak_m=[motion-peak @ weights],
                           extension_m=np.zeros((n, 1)), extension_peak_m=(stretch-wave @ weights)[:, None])
    corrected = {}
    for sign in ("positive", "negative"):
        corrected[sign] = {key: raw[sign][key]+value for key, value in delta[sign].items()}
    return dict(raw=raw, corrected=corrected)
