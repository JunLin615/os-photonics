"""Coherent readout bounds for the depth-resolved finite periodic heat model."""
from .guided_moment_feedback import moment_feedback
from .guided_lateral import modal_bands, _opd_modes, _midpoint_series
from .guided_sideband_bound import _probe_disk


def feedback_bands(*, coating, mechanics, samples, orders, midpoints, **settings):
    """Check exact deposition on fixed feedback and aperture grids.

    Return total and motion-increment fields by aperture and signed order.
    Compare the same solution with spatially common support motion.
    The field bounds omit numerical rounding and sampling error.
    """
    import numpy as np

    if type(midpoints) is not int or midpoints <= settings["modes"] or midpoints % 2:
        raise ValueError("need even midpoint count exceeding the largest cosine degree")
    test = moment_feedback(**settings, modal_errors=True)
    if test["status"] != "local":
        return dict(status="unresolved_feedback", feedback=test)
    row = test["cycle"]
    coeff = row["cosine_K"]
    thermal = settings["thermal"]
    length, frequency = settings["length_m"], settings["frequency_Hz"]
    result = modal_bands(thermal=thermal, length_m=length, frequency_Hz=frequency,
                         cosine_K=coeff, support_W=row["support_W"], bath_K=settings["bath_K"],
                         coating=coating, mechanics=mechanics, samples=samples,
                         orders=orders, midpoints=midpoints)
    if result["status"] != "computed":
        return dict(status="unresolved_readout")
    temporal = np.where(np.arange(len(coeff)) == 0, 1., 2.)
    spatial = np.where(np.arange(coeff.shape[2]) == 0, 1., .5)
    temperature = test["temperature_error_K"]
    peak = temporal @ temperature.sum(axis=2)
    center = _midpoint_series(coeff, midpoints)
    base = settings["bath_K"]+center[0].real
    wiggle = 2*abs(center[1:]).sum(axis=0)+peak[:, None]
    low = (base-wiggle).min(axis=1)
    high = (base+wiggle).max(axis=1)
    if low.min() < coating["valid_K"][0] or high.max() > coating["valid_K"][1]:
        return dict(status="unresolved_probe_range")
    try:
        derivative = _probe_disk(coating, (low+high)/2, (high-low)/2).g.upper()
    except ArithmeticError:
        return dict(status="unresolved_disk")
    # Discrete cosine and temporal harmonics are orthogonal on these grids.
    rms = np.sqrt(np.einsum("f,fjm,m->j", temporal, temperature**2, spatial))
    index = derivative @ rms
    wave = 2*np.pi*1e9/coating["wavelength_nm"]
    paths = wave*_opd_modes(thermal, length, frequency, row["support_W"], **mechanics)
    path_error = wave*abs(_opd_modes(thermal, length, frequency, test["support_mode_error_W"], **mechanics))
    weights = np.array([np.ones(midpoints), np.repeat([1., -1.], midpoints//2)])/midpoints
    out = dict(status="bounded", temperature_rms_K=rms, index_error=index)
    for label, prefix, count in (("local", "", len(spatial)), ("common", "common_", 1)):
        motion = np.sqrt(temporal @ (path_error[:, :count]**2) @ spatial[:count])
        phase = min(2., temporal @ abs(paths[:, :count]).sum(axis=1))
        error = motion+index*np.array([1., phase])
        values = np.array([weights @ result[prefix+k].T for k in ("total", "change")])
        if not np.isfinite(error).all():
            return dict(status="unresolved_numerical")
        out[label] = dict(field=values, error=error, motion_error=motion)
    return out
