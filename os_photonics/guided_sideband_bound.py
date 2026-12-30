"""From periodic thermal residuals to signed complex probe sideband bounds."""
from .film_loads import _finite
from .guided_feedback import thermal_matrix, _support_factor
from .guided_replay import replay
from .guided_residual import _Jet, _Disk, feedback_bound


def _probe_disk(coating, center, radius):
    """Analytic extension of the reflection, without intensity products."""
    import numpy as np
    layer = coating["layers"][0]
    count = len(center)
    dn = layer["dn_dK"]
    indices = layer["n"]+dn*(center-coating["reference_K"])
    basis = dn*np.eye(count)
    step = _Jet(_Disk(2j*np.pi*layer["thickness_nm"]/(count*coating["wavelength_nm"])))
    half = _Jet(_Disk(.5))
    e, h = _Jet(_Disk(1.)), _Jet(_Disk(coating["substrate_n"]))
    for j in reversed(range(count)):
        n = _Jet(_Disk(indices[j], abs(dn)*radius[j]), _Disk(basis[j]))
        p = step*n
        left, right = (-p).exponential(), p.exponential()
        c, s = half*(left+right), half*(left+-right)
        e, h = c*e+s*n.inverse()*h, c*h+s*n*e
    return (e+-h)*(e+h).inverse()


def _tail(thermal, frequency_Hz, E_Pa, nu, density_kg_m3, mass_per_s, alpha_per_K):
    """Uniform absolute reflected OPD per watt above a positive frequency."""
    import numpy as np
    h = thermal["height_m"]
    k = thermal["conductivity_W_mK"]
    axial = E_Pa*(1-nu)/((1+nu)*(1-2*nu))
    w = 2*np.pi*frequency_Hz
    a = h*np.sqrt(1j*w*thermal["capacity_J_m3K"]/k)
    b = h*np.sqrt(density_kg_m3*(-w*w+1j*w*mass_per_s)/axial)
    scale = 2*h*h*abs(alpha_per_K)*(1+nu)/((1-nu)*k*thermal["area_m2"])
    return scale/(abs(a)*a.real*np.tanh(b.real))


def sideband_bound(*, thermal, power_W, frequency_Hz, bath_K, pump, incident_W, peak_W,
                   phases, radius_K, subdivisions, coating, mechanics, samples, strip, orders,
                   pump_strip=None):
    """Bound complex Fourier errors of a local full-face periodic solution.

    orders gives signed integer field orders, samples the probe DFT size,
    phases the pump residual partition and strip the analytic half-width
    in phase radians. Requires strictly positive support mass damping.
    """
    import numpy as np
    if (not _finite(strip) or strip <= 0 or type(samples) is not int or samples < 1
            or not isinstance(orders, (list, tuple)) or not orders
            or any(type(m) is not int or 2*abs(m) >= samples for m in orders)
            or not _finite(mechanics["mass_per_s"]) or mechanics["mass_per_s"] <= 0):
        raise ValueError("need positive damping, analytic strip and resolved signed orders")
    shared = dict(thermal=thermal, power_W=power_W, frequency_Hz=frequency_Hz,
                  bath_K=bath_K, subdivisions=subdivisions)
    test = feedback_bound(**shared, pump=pump, incident_W=incident_W, peak_W=peak_W,
                          phases=phases, radius_K=radius_K, pump_strip=pump_strip)
    if test["status"] != "local":
        return dict(status="unresolved_feedback", feedback=test)
    r = replay(**shared, phases=samples, coating=coating, **mechanics)
    if r["status"] != "computed":
        return dict(status="unresolved_replay", stage=r["status"])
    eps = test["error_K"]
    low, high = r["envelope"]["interval_K"]
    if low-eps < coating["valid_K"][0] or high+eps > coating["valid_K"][1]:
        return dict(status="unresolved_probe_range")
    p = np.asarray(power_W, complex)
    wave = 2*np.pi*1e9/coating["wavelength_nm"]
    temperatures, factors = [], []
    for m, q in enumerate(p):
        hz = m*frequency_Hz
        g, _, ratio = thermal_matrix(**thermal, frequency_Hz=hz)
        temperatures.append(g @ q)
        factors.append(abs(_support_factor(thermal, hz, **mechanics)*ratio))
    tail = _tail(thermal, len(p)*frequency_Hz, **mechanics)
    # Each layer power error has RMS no larger than its sup norm.
    # Passivity bounds the reference reflection magnitude by one.
    power = test["power_error_W"]+eps*test["row_sum_W_K"]
    motion = wave*(np.maximum(tail, np.max(factors, axis=0)) @ power)
    center = bath_K+np.real(temperatures[0])
    harmonics = np.abs(temperatures)[1:]
    modes = np.arange(1, len(p))
    try:
        real = _probe_disk(coating, center, 2*harmonics.sum(axis=0)+eps)
        index = eps*real.g.upper().sum()
        extended = _probe_disk(coating, center, 2*np.cosh(strip*modes) @ harmonics)
        phase = 2*wave*(np.sinh(strip*modes) @ abs(r["opd_m"][1:]))
        # Sum both geometric alias tails, using the nearer alias distance.
        alias = (2*extended.v.upper()*np.exp(phase-(samples-np.abs(orders))*strip)
                 /(-np.expm1(-samples*strip)))
    except ArithmeticError:
        return dict(status="unresolved_strip")
    bound = index+motion+alias
    if not np.isfinite(bound).all():
        return dict(status="unresolved_bound")
    coefficients = np.fft.fft(r["field"], norm="forward")[list(orders)]
    return dict(status="bounded", orders=list(orders), field=coefficients,
                index_error=index, motion_error=motion, alias_error=alias, error=bound,
                temperature_error_K=eps, tail_m_W=tail)
