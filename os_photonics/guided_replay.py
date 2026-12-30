"""One-way finite-amplitude probe replay under prescribed absorbed powers."""
from .film_loads import _finite
from .guided_feedback import thermal_matrix, _support_factor
from .guided_periodic import _stack
from .guided_range import film_range


def replay(*, thermal, power_W, frequency_Hz, bath_K, subdivisions, phases, coating,
           E_Pa, nu, density_kg_m3, mass_per_s, alpha_per_K):
    """Compute the complex reflected field over one cycle, from the vacuum side.

    Use film_range power conventions. A lossless fixed-thickness homogeneous
    probe layer is evaluated at the mean temperature of each thermal cell.
    reflection excludes support motion. Multiply by motion to get the field.
    """
    import numpy as np

    envelope = film_range(thermal=thermal, power_W=power_W, frequency_Hz=frequency_Hz,
                          bath_K=bath_K, valid_K=coating["valid_K"], subdivisions=subdivisions,
                          phases=phases)
    wavelength = coating["wavelength_nm"]
    ref = coating["reference_K"]
    valid = coating["valid_K"]
    if (not all(_finite(v) and v > 0 for v in (E_Pa, density_kg_m3, wavelength, coating["substrate_n"]))
            or not _finite(nu) or not -1 < nu < .5 or not _finite(mass_per_s) or mass_per_s < 0
            or not _finite(alpha_per_K) or len(coating["layers"]) != 1
            or not _finite(ref) or not valid[0] <= ref <= valid[1]):
        raise ValueError("check elastic support and optical material range")
    layer = coating["layers"][0]
    if (layer["expansion_per_K"] != 0 or not _finite(layer["thickness_nm"])
            or not np.isclose(layer["thickness_nm"]*1e-9, thermal["cap"]["thickness_m"], rtol=1e-12, atol=0)
            or not _finite(layer["n"]) or not _finite(layer["dn_dK"])
            or min(layer["n"]+layer["dn_dK"]*(t-ref) for t in valid) <= 0):
        raise ValueError("need positive probe index and matched fixed thickness")

    def sample(x):
        return np.fft.irfft(x, n=phases, axis=0, norm="forward")

    p = np.asarray(power_W, complex)
    modes = np.arange(len(p), dtype=float)
    samples = sample(p)
    # Piecewise linear interpolation in phase with curvature allowance.
    margin = (2*np.pi/phases)**2/4*(modes**2 @ abs(p))
    lower = float((samples.min(axis=0)-margin).min())
    info = dict(envelope=envelope, power_floor_W=lower)
    if not np.isfinite(lower):
        raise ValueError("nonfinite power floor")
    if samples.min() < 0:
        return dict(info, status="negative_power")
    if lower < 0:
        return dict(info, status="unresolved_power")
    if envelope["status"] != "inside":
        return dict(info, status="outside_range" if envelope["status"] == "outside" else "unresolved_range")

    rise, opd, transmitted = [], [], []
    for m, powers in enumerate(p):
        hz = m*frequency_Hz
        matrix, _, ratio = thermal_matrix(**thermal, frequency_Hz=hz)
        factor = _support_factor(thermal, hz, E_Pa, nu, density_kg_m3, mass_per_s, alpha_per_K)
        rise.append(matrix @ powers)
        transmitted.append(ratio @ powers)
        opd.append(factor*transmitted[-1])
    temperature = bath_K+sample(rise)
    if not valid[0] <= temperature.min() <= temperature.max() <= valid[1]:
        return dict(info, status="unresolved_range")
    indices = layer["n"]+layer["dn_dK"]*(temperature-ref)
    phase = 2*np.pi*layer["thickness_nm"]/(thermal["count"]*wavelength)
    reflection, _ = _stack(indices, coating["substrate_n"], phase)
    motion = np.exp(2j*np.pi*1e9*sample(opd)/wavelength)
    if not np.isfinite(motion).all():
        raise ValueError("nonfinite reflected path")
    return dict(info, status="computed", temperature_K=temperature, opd_m=np.asarray(opd),
                reflection=reflection, motion=motion, field=reflection*motion,
                support_W=np.asarray(transmitted))


def motion_bands(*, reflection, opd_m, wavelength_nm, orders):
    """Combine periodic film reflection with an independently calculated path.

    reflection is sampled uniformly starting at zero phase. opd_m gives
    DC and positive complex Fourier coefficients of reflected support OPD.
    Return each signed order and its change from a fixed support at zero OPD.
    """
    import numpy as np

    r, path = np.asarray(reflection), np.asarray(opd_m)
    if (not all(a.dtype.kind in "fiuc" and a.ndim == 1 and a.size and np.isfinite(a).all()
                for a in (r, path)) or not _finite(wavelength_nm) or wavelength_nm <= 0
            or path[0].imag != 0 or len(r) <= 2*(len(path)-1)
            or not isinstance(orders, (list, tuple)) or not orders
            or any(type(m) is not int or abs(m)*2 >= len(r) for m in orders)):
        raise ValueError("need sampled reflection, resolved real path and signed orders")
    phase = (2j*np.pi*1e9/wavelength_nm)*np.fft.irfft(path, n=len(r), norm="forward")
    if not np.isfinite(phase).all():
        raise ValueError("nonfinite support phase")
    def bands(x):
        return np.fft.fft(x, norm="forward")[list(orders)]
    fixed = bands(r)
    change = bands(r*np.expm1(phase))
    return dict(orders=list(orders), fixed=fixed, change=change, total=fixed+change)
