"""Coherent readout bounds for the depth-resolved finite periodic heat model."""
from .guided_moment_feedback import moment_feedback
from .guided_lateral import modal_bands, _opd_modes, _midpoint_series
from .guided_sideband_bound import _probe_disk


def _weights(size):
    """Integrate the even cosine interpolant over full and signed half apertures."""
    import numpy as np
    m = np.arange(1, size)
    half = 2*np.sin(np.pi*m/2)/(np.pi*m)
    coeff = np.zeros(2*size, complex)
    coeff[m] = half*np.exp(.5j*np.pi*m/size)
    return np.array([np.ones(size), 2*np.fft.ifft(coeff, norm="forward").real[:size]])/size


def _alias_factor(size, width):
    """Ratio to unweighted spatial tail for either normalized aperture."""
    import numpy as np
    # Even N. For N+j below 2N the midpoint alias is minus cos(N-j),
    # with opposite signed half-aperture integrals before negation.
    m = np.arange(size+1, 2*size, 2)
    difference = (2/np.pi)*(1./(2*size-m)-1./m)
    first = .5*(-np.expm1(-width))*(difference @ np.exp(-width*(m-size)))
    return first+np.exp(-width*size)


def _analytic(coating, low, high, coeff, path, orders, samples, midpoints, strips):
    """Spatial interpolation error at real phases and temporal alias at real x."""
    import numpy as np
    time, space = strips
    h = np.arange(len(coeff))
    m = np.arange(coeff.shape[2])
    wt = np.where(h == 0, 1., 2.)
    center, radius = (low+high)/2, (high-low)/2
    def magnitudes(dt, dp):
        r = _probe_disk(coating, center, radius+dt).v.upper()
        return r*np.array([np.exp(dp), np.expm1(dp)+2])
    growth = np.sinh(space*m)
    maximum = magnitudes(wt @ (abs(coeff) @ growth), wt @ (abs(path) @ growth[:path.shape[1]]))
    # Omitted cosines and their aliases have weights at most one.
    x = 4*maximum*np.exp(-midpoints*space)/(-np.expm1(-space))
    growth = 2*np.sinh(time*h)
    maximum = magnitudes(growth @ abs(coeff).sum(axis=2), growth @ abs(path).sum(axis=1))
    t = 2*maximum*np.exp(-(samples-max(map(abs, orders)))*time)/(-np.expm1(-samples*time))
    return x, t


def feedback_bands(*, coating, mechanics, samples, orders, midpoints, strips=None, **settings):
    """Check exact deposition on fixed feedback and aperture grids.

    Return total and motion-increment fields by aperture and signed order.
    Compare the same solution with spatially common support motion.
    strips=(time,space) in phase radians and normalized lateral angle
    radians switches to continuous readout of the same finite heat modes.
    All bounds omit rounding and feedback sampling error.
    """
    import numpy as np

    if type(midpoints) is not int or midpoints <= settings["modes"] or midpoints % 2:
        raise ValueError("need even midpoint count exceeding the largest cosine degree")
    if strips is not None:
        from .film_loads import _finite
        if len(strips) != 2 or not all(_finite(x) and x > 0 for x in strips):
            raise ValueError("need positive time and space half-widths")
    test = moment_feedback(**settings, modal_errors=True)
    if test["status"] != "local":
        return dict(status="unresolved_feedback", feedback=test)
    return _read(test, settings, coating, mechanics, samples, orders, midpoints, strips)


def _read(test, settings, coating, mechanics, samples, orders, midpoints, strips,
          extra_peak=0., extra_rms=0., extra_motion=0., signed_tail=None, motion_projection=None,
          temperature_projection=None):
    import numpy as np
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
    peak = temporal @ temperature.sum(axis=2)+extra_peak
    if strips is not None:
        # Even reflection supplies the neighboring midpoint outside
        # each endpoint, so linear interpolation covers the entire span.
        curvature = temporal @ (abs(coeff) @ (np.pi*np.arange(len(spatial)))**2)
        peak += curvature/(8*midpoints**2)
    center = _midpoint_series(coeff, midpoints)
    base = settings["bath_K"]+center[0].real
    wiggle = 2*abs(center[1:]).sum(axis=0)+peak[:, None]
    low = (base-wiggle).min(axis=1)
    high = (base+wiggle).max(axis=1)
    if low.min() < coating["valid_K"][0] or high.max() > coating["valid_K"][1]:
        return dict(status="unresolved_probe_range")
    try:
        probe = _probe_disk(coating, (low+high)/2, (high-low)/2)
        disk = probe.g
        derivative = disk.upper()
    except ArithmeticError:
        return dict(status="unresolved_disk")
    # Discrete cosine and temporal harmonics are orthogonal on these grids.
    rms = np.sqrt(np.einsum("f,fjm,m->j", temporal, temperature**2, spatial))+extra_rms
    index = derivative @ rms
    wave = 2*np.pi*1e9/coating["wavelength_nm"]
    paths = wave*_opd_modes(thermal, length, frequency, row["support_W"], **mechanics)
    path_error = wave*abs(_opd_modes(thermal, length, frequency, test["support_mode_error_W"], **mechanics))
    weights = np.array([np.ones(midpoints), np.repeat([1., -1.], midpoints//2)])/midpoints
    if strips is not None:
        weights = _weights(midpoints)
    out = dict(status="bounded", temperature_rms_K=rms, index_error=index)
    for label, prefix, count in (("local", "", len(spatial)), ("common", "common_", 1)):
        motion = np.sqrt(temporal @ (path_error[:, :count]**2) @ spatial[:count])
        depth_motion = motion
        motion += extra_motion
        phase = min(2., temporal @ abs(paths[:, :count]).sum(axis=1))
        error = motion+index*np.array([1., phase])
        if strips is not None:
            try:
                x, t = _analytic(coating, low, high, coeff, paths[:, :count], orders, samples, midpoints, strips)
            except ArithmeticError:
                return dict(status="unresolved_strip")
            error += x+t
            out[label+"_quadrature"] = dict(space=x, time=t)
        if signed_tail is not None:
            tail_rms, projected = signed_tail
            # Only the total has an unsuppressed linear temperature term.
            # Retain the full disk radius and the variation of nominal motion.
            linear = abs(disk.c).sum()*max(0., (1-phase)*tail_rms-projected)
            saved = np.array([linear, 0.])
            weighted = _alias_factor(midpoints, strips[1])*x
            base = motion+index*np.array([1., phase])
            out[label+"_alternatives"] = dict(weighted=base+weighted+t, signed=error-saved,
                                              joint=base-saved+weighted+t)
            if motion_projection is not None:
                linear_motion, tail_motion = motion_projection
                linear_motion = linear_motion.copy()
                linear_motion += depth_motion+tail_motion
                if label == "common":
                    linear_motion[1] = 0.
                # r_true * exp(i*nominal) * (exp(i*delta)-1).
                # The constant reflection times i*delta is projected.
                # Retain the full RMS for coefficient variation and
                # integrate the quadratic remainder by mean square.
                remainder = (probe.v.r+abs(probe.v.c)*phase)*motion+.5*motion**2
                refined = np.minimum(motion, abs(probe.v.c)*linear_motion+remainder)
                nonmotion = index*np.array([1., phase])-saved+weighted+t
                out[label+"_projection"] = dict(linear_phase=linear_motion, remainder=remainder,
                                                  motion=refined, error=nonmotion[:, None, None]+refined)
                if temperature_projection is not None:
                    # Constant derivative times delta T at unit phase. The
                    # disk radius and nominal phase variation keep full RMS.
                    linear_index = temperature_projection @ abs(disk.c)
                    variation = (disk.r+phase*abs(disk.c)) @ rms
                    reduced = nonmotion[:, None, None]+refined
                    reduced[0] = np.minimum(reduced[0], linear_index+variation+weighted[0]+t[0]+refined)
                    out[label+"_temperature"] = dict(linear=linear_index, variation=variation,
                                                       error=reduced)
        values = np.array([weights @ result[prefix+k].T for k in ("total", "change")])
        if not np.isfinite(error).all():
            return dict(status="unresolved_numerical")
        out[label] = dict(field=values, error=error, motion_error=motion)
    return out
