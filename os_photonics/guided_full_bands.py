"""Continuous detector integrals for all-order strip diffusion."""
from .film_loads import _finite
from .guided_feedback import thermal_matrix
from .guided_moment_continuous import _residual, continuous_feedback
from .guided_moment_bands import _read
from .guided_aperture_bound import _motion


def _project_motion(transfer, orders, global_gain):
    """Support OPD gain per source watt for full and half-difference apertures."""
    import numpy as np
    # Normalized spatial cosine basis is sqrt(2)*cos(m*pi*x) for m>0.
    # Bound uncomputed odd terms by the global gain and sum m^-2.
    m = transfer.shape[1]-1
    odd = np.arange(1, m+1, 2)
    resolved = abs(transfer[:, odd])**2 @ (1./odd**2)
    split = np.sqrt(8*(resolved+global_gain**2/m))/np.pi
    gains = np.array([abs(transfer[:, 0]), split])
    result = np.full((2, len(orders)), float(global_gain))
    for i, order in enumerate(orders):
        if abs(order) < len(transfer):
            result[:, i] = np.minimum(global_gain, gains[:, abs(order)])
    # Real sources have conjugate temporal pairs of equal energy.
    return result/np.sqrt(np.where(np.asarray(orders) == 0, 1., 2.))


def _project_temperature(depth, orders, feedback, scale):
    """Layer-wise constant-derivative temperature errors by aperture and order."""
    import numpy as np
    modes = depth.shape[-1]-1
    half = np.zeros(modes+1)
    odd = np.arange(1, modes+1, 2)
    half[odd] = 2/(np.pi*odd)
    # Only odd cosines contribute to the half difference. Above cutoff
    # use |coefficient| <= scale[j]/m³ and integrate m^-4 from modes.
    full = depth[:, :, 0]
    split = depth @ half+2*scale[:, None]/(3*np.pi*modes**3)
    j = np.abs(orders)
    result = np.zeros((2, len(j), depth.shape[1]))
    inside = j < len(depth)
    result[:, inside, :] = np.stack((full, split))[:, j[inside], :]
    # Feedback and source time truncation share a real sup-norm bound.
    return result+feedback/np.sqrt(np.where(j[:, None] == 0, 1., 2.))


def full_bands(*, coating, mechanics, samples, orders, probes, **settings):
    """Evaluate several readout resolutions for a single feedback solution.

    Each probe supplies modes, midpoints and analytic strips (time, space).
    Thermal feedback uses segment and layer means. Probe temperature uses
    the local layer mean at each x. Assumes linear expansion of the support.
    """
    import numpy as np
    from .guided_lateral import _opd_modes
    if not isinstance(orders, (tuple, list)) or not orders or any(type(j) is not int for j in orders):
        raise ValueError("need integer receiver orders")
    if (not probes or not all(type(p["modes"]) is int and p["modes"] > 0
            and type(p["midpoints"]) is int and p["midpoints"] > p["modes"] and not p["midpoints"] % 2
            and len(p["strips"]) == 2 and all(_finite(x) and x > 0 for x in p["strips"]) for p in probes)):
        raise ValueError("check probe modes, even midpoint grid and analytic strips")
    test = continuous_feedback(**settings, return_center=True)
    if test["status"] != "local":
        return dict(status="unresolved_feedback", feedback=test)
    t = test["temperature_rise_K"]
    profiles = []
    degree = settings.get("depth_degree") or settings["degree"]
    _residual(dict(settings, degree=degree), t, max(p["modes"] for p in probes), profiles)
    thermal = settings["thermal"]
    length, freq = settings["length_m"], settings["frequency_Hz"]
    top = thermal_matrix(**thermal, frequency_Hz=0.)[1].real
    source = test["source_error_W"]
    feedback = float(top @ source)
    height, k = thermal["height_m"], thermal["conductivity_W_mK"]
    nu = mechanics["nu"]
    scale = abs(2*height**2*mechanics["alpha_per_K"]*(1+nu)/((1-nu)*k*thermal["area_m2"]))
    wave = 2*np.pi*1e9/coating["wavelength_nm"]
    rows = []
    for probe in probes:
        m = probe["modes"]
        # The motion gain is independent of the input powers.
        response = _motion(thermal, length, freq, m, np.zeros_like(t), settings["edges"], mechanics)
        if response is None:
            rows.append(dict(status="unresolved_motion"))
            continue
        gain = response[0]
        source_motion = wave*gain*source.sum()
        # The omitted cosine amplitudes are bounded by C/j³. Use
        # sum j^-6 <= 1/(5m^5) and normalized cosine mean square 1/2.
        rms_tail = test["temperature_scale_K"]/np.sqrt(10.*m**5)
        peak_tail = test["temperature_scale_K"]/(2*m*m)
        mu = mechanics["E_Pa"]/(2*(1+nu))
        axial = 2*mu*(1-nu)/(1-2*nu)
        cutoff = (m+1)*np.pi/length
        margin = mu*cutoff**2-mechanics["density_kg_m3"]*(2*np.pi*(len(t)-1)*freq)**2
        motion_scale = scale*(length/(height*np.pi))**2/np.tanh(height*np.sqrt(margin/axial))
        tail_motion = wave*motion_scale*2*thermal["count"]*test["jump_W"]/(np.pi*np.sqrt(10.*m**5))
        def read(key):
            return np.array([v[key][:m+1] for v in profiles])
        fixed = dict(cycle=dict(cosine_K=read("temperature_K").transpose(0, 2, 1), support_W=read("support_W")),
                     temperature_error_K=read("temperature_tail_K").transpose(0, 2, 1),
                     support_mode_error_W=read("support_tail_W"))
        projected = 2*test["temperature_scale_K"]/(3*np.pi*m**3)
        transfer = _opd_modes(thermal, length, freq, np.ones_like(fixed["cycle"]["support_W"]), **mechanics)
        projected_motion = wave*source.sum()*_project_motion(transfer, orders, gain)
        temperature = _project_temperature(fixed["temperature_error_K"], orders, feedback,
                                           test["harmonic_scale_K"])
        result = _read(fixed, settings, coating, mechanics, samples, orders, probe["midpoints"],
                       probe["strips"], feedback+peak_tail, feedback+rms_tail, source_motion+tail_motion,
                       signed_tail=(rms_tail, projected), motion_projection=(projected_motion, tail_motion),
                       temperature_projection=temperature)
        result.update(source_K=feedback, spatial_rms_K=rms_tail, spatial_peak_K=peak_tail,
                      source_motion=source_motion, spatial_motion=tail_motion)
        rows.append(result)
    return dict(status="computed", probes=rows, feedback=test)
