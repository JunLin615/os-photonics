"""Truncated harmonic balance for a full-face thermally nonlinear pump."""
from .film_loads import _finite
from .guided_feedback import operating_point, port_matrix, _support_factor


def _stack(index, substrate, phase_length):
    """Time-batched reflection and absorption via transmitted-wave normalization."""
    import numpy as np

    # Start with unit transmitted electric field and propagate back
    # toward vacuum. Restricted to moderate attenuation.
    e = np.ones(len(index), complex)
    h = substrate*e
    flux = [np.full(len(e), substrate)]
    for n in index.T[::-1]:
        a = phase_length*n
        c, s = np.cos(a), -1j*np.sin(a)
        e, h = c*e+s*h/n, c*h+s*n*e
        flux.append((e*h.conj()).real)
    incident = (e+h)/2
    loss = np.diff(np.array(flux), axis=0)[::-1].T/abs(incident[:, None])**2
    r = (e-h)/(2*incident)
    if (not np.isfinite(loss).all() or not np.isfinite(r).all()
            or np.max(abs(loss.sum(axis=1)+abs(r)**2+substrate/abs(incident)**2-1)) > 1e-9):
        raise ValueError("unresolved transmitted-wave transfer")
    return r, loss


def periodic(*, pump, thermal, incident_W, bath_K, tolerance_K, steps, frequency_Hz, peak_W,
             order, phases, coating, E_Pa, nu, density_kg_m3, mass_per_s, alpha_per_K,
             support_port=None):
    """Compute finite-amplitude periodic pump heating and complex probe sidebands.

    The field series uses exp(+i m Omega t). Supply a homogeneous, fixed
    thickness probe layer sharing the pump thickness and temperature range.
    Each Fourier coefficient is one-sided in the complex series, without
    doubling even for the real temperature and power signals.
    Optional support_port provides sampled bare support temperature and
    reflected OPD per watt in place of the analytic AC support. The DC
    thermal impedance must match the steady initialization model.
    """
    import numpy as np

    if (type(order) is not int or order < 1 or type(phases) is not int or phases <= 2*order
            or not _finite(frequency_Hz) or frequency_Hz <= 0 or not _finite(peak_W)
            or not _finite(incident_W) or abs(peak_W) > incident_W
            or not all(_finite(v) and v > 0 for v in (E_Pa, density_kg_m3, coating["wavelength_nm"],
                                                       coating["substrate_n"]))
            or not _finite(nu) or not -1 < nu < .5 or not _finite(mass_per_s) or mass_per_s < 0
            or not _finite(alpha_per_K) or len(coating["layers"]) != 1
            or coating["valid_K"] != pump["valid_K"] or coating["reference_K"] != pump["reference_K"]):
        raise ValueError("need resolved positive drive, passive support and matched optical temperature range")
    layer = coating["layers"][0]
    if (layer["expansion_per_K"] != 0 or layer["thickness_nm"] != pump["thickness_nm"]
            or not _finite(layer["n"]) or not _finite(layer["dn_dK"])
            or min(layer["n"]+layer["dn_dK"]*(t-pump["reference_K"]) for t in pump["valid_K"]) <= 0):
        raise ValueError("require positive probe index and shared fixed thickness")
    dc = operating_point(pump=pump, thermal=thermal, incident_W=incident_W, bath_K=bath_K,
                         tolerance_K=tolerance_K, steps=steps)
    if dc["status"] != "local":
        return dict(status=dc["status"], stage="DC")
    frequencies = [j*frequency_Hz for j in range(order+1)]
    impedances = [None]*len(frequencies)
    if support_port is not None:
        if set(support_port) != {"frequency_Hz", "impedance_K_W", "opd_m_W"}:
            raise ValueError("supply frequencies, front impedance and reflected OPD per watt")
        freq, impedances, mechanics = [np.asarray(support_port[key]) for key in
                                         ("frequency_Hz", "impedance_K_W", "opd_m_W")]
        steady = thermal["height_m"]/(thermal["area_m2"]*thermal["conductivity_W_mK"])
        if (not all(row.shape == (len(frequencies),) and row.dtype.kind in "fiuc" and
                    np.isfinite(row).all() for row in (freq, impedances, mechanics))
                or freq.dtype.kind == "c" or not np.array_equal(freq, frequencies)
                or mechanics[0].imag != 0 or impedances[0].imag != 0
                or not np.isclose(impedances[0], steady, rtol=1e-11, atol=0)):
            raise ValueError("check support frequency alignment, finite values and common DC thermal model")
        impedances = [None, *impedances[1:]]
    g, top, ratio = map(np.array, zip(*(port_matrix(**thermal, frequency_Hz=f, support_K_W=z)
                                        for f, z in zip(frequencies, impedances))))
    count = thermal["count"]
    angles = 2*np.pi*np.arange(phases)/phases
    intensity = incident_W+peak_W*np.cos(angles)
    phase_length = 2*np.pi*pump["thickness_nm"]/count
    temp = np.broadcast_to(dc["temperature_K"], (phases, count))
    low, high = pump["valid_K"]

    def sample(coeff):
        return np.fft.irfft(coeff, n=phases, axis=0, norm="forward")

    for i in range(steps):
        delta = temp-pump["reference_K"]
        index = complex(*pump["n"])+complex(pump["dn_dK"], pump["dk_dK"])*delta
        _, absorption = _stack(index, pump["substrate_n"], phase_length/pump["wavelength_nm"])
        if absorption.min() < 0:
            raise ValueError("unresolved layer dissipation")
        spectrum = np.fft.rfft(intensity[:, None]*absorption, axis=0, norm="forward")
        q = spectrum[:order+1]
        rise = np.einsum("ijk,ik->ij", g, q)
        updated = bath_K+sample(rise)
        residual = float(np.max(abs(updated-temp)))
        info = dict(steps=i+1, residual_K=residual)
        if updated.min() < low or updated.max() > high:
            return dict(info, status="unresolved_range", stage="iteration")
        temp = updated
        if residual <= tolerance_K:
            break
    else:
        return dict(info, status="unresolved", stage="iteration")
    surface = (top*q).sum(axis=1)
    def interval(coeff):
        variation = 2*np.sum(abs(coeff[1:]), axis=0)
        return [float(np.min(bath_K+coeff[0].real-variation)),
                float(np.max(bath_K+coeff[0].real+variation))]
    info.update(cell_range_K=interval(rise), surface_range_K=interval(surface),
                temperature_rise_K=rise, surface_rise_K=surface, power_W=q,
                omitted_power_max_W=float(np.max(abs(spectrum[order+1:]), initial=0.)))
    for key in ("cell_range_K", "surface_range_K"):
        lo, hi = info[key]
        if lo < low or hi > high:
            return dict(info, status="unresolved_range", stage=key)
    if support_port is None:
        mechanics = [_support_factor(thermal, f, E_Pa, nu, density_kg_m3, mass_per_s, alpha_per_K)
                      for f in frequencies]
    path = np.asarray(mechanics)*(ratio*q).sum(axis=1)
    probe_n = layer["n"]+layer["dn_dK"]*(temp-coating["reference_K"])
    reflection, _ = _stack(probe_n, coating["substrate_n"], phase_length/coating["wavelength_nm"])
    field = reflection*np.exp(2j*np.pi*1e9*sample(path)/coating["wavelength_nm"])
    coefficients = np.fft.fft(field, norm="forward")
    return dict(info, status="computed", opd_m=path, carrier=coefficients[0],
                positive=coefficients[1:order+1], negative=coefficients[-1:-order-1:-1])
