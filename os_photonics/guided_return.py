"""Installed rectangular pump to reflected coating sidebands with range diagnostics."""
import json
import sys

from .film_loads import _finite, _vector
from .guided_coating import guided_coating
from .guided_patch import guided_patch
from .guided_temperature import guided_temperature


def compare(*, source, size_m, pump_m, probe_m, frequency_Hz, heat_W, force_N,
            bath_K, material, coating, coarse, limits):
    """Compare two resolutions of a prescribed harmonic return in SI units."""
    if (not isinstance(source, str) or not source.strip() or not _vector(size_m, 3)
            or min(size_m) <= 0 or not _vector(heat_W, 2) or not _vector(force_N, 2)
            or not _finite(bath_K) or bath_K <= 0 or not _finite(frequency_Hz) or frequency_Hz <= 0
            or set(coarse) != {"thermal_order", "divisions", "path_order", "quadrature"}
            or not all(type(v) is int and v > 0 for v in coarse.values())
            or set(limits) != {"absolute", "relative"}
            or not all(_finite(v) and v >= 0 for v in limits.values())):
        raise ValueError("need a named physical study, positive resolutions and nonnegative limits")
    if (set(material) != {"E_Pa", "nu", "alpha_per_K", "density_kg_m3", "mass_per_s",
                          "conductivity_W_mK", "capacity_J_m3K"}
            or set(coating) != {"wavelength_nm", "substrate_n", "layers", "reference_K", "valid_K"}
            or not _vector(coating["valid_K"], 2) or not 0 < coating["valid_K"][0] <= bath_K <= coating["valid_K"][1]):
        raise ValueError("supply complete material, coating and bath within valid_K")
    if (not isinstance(probe_m, (list, tuple)) or len(probe_m) != 2
            or any(not _vector(p, 2) or not 0 <= p[0] < p[1] <= length for p, length in zip(probe_m, size_m))):
        raise ValueError("probe must lie within the front face")
    try:
        import numpy as np
        from scipy.interpolate import RegularGridInterpolator
    except ImportError as exc:
        return dict(status="unsupported", source=source, reason="Install numpy and scipy", detail=str(exc))

    study = dict(source=source, frequency_Hz=frequency_Hz, limits=limits)
    def calculate(grid):
        t = guided_temperature(size_m=size_m, pump_m=pump_m, dc_W=heat_W[0], peak_W=heat_W[1],
                               frequency_Hz=frequency_Hz, order=grid["thermal_order"],
                               divisions=grid["divisions"], conductivity_W_mK=material["conductivity_W_mK"],
                               capacity_J_m3K=material["capacity_J_m3K"])
        lo, hi = t["peak_rise_K"]
        row = dict(grid=grid, peak_rise_K=[lo, hi])
        ceiling = coating["valid_K"][1]-bath_K
        if hi > ceiling:
            return dict(row, status="out_of_range" if lo > ceiling else "unresolved_range")
        u, weights = np.polynomial.legendre.leggauss(grid["quadrature"])
        nodes = [a+(u+1)*(b-a)/2 for a, b in probe_m]
        xy = np.stack(np.meshgrid(*nodes), axis=-1).reshape(-1, 2)
        axes = [np.linspace(0, length, grid["divisions"]+1) for length in size_m[:2]]

        def sample(key):
            return RegularGridInterpolator(axes, t[key])(xy)

        def path(j):
            return guided_patch(size_m=size_m, pump_m=pump_m, sample_xy_m=xy.tolist(),
                                heat_W=heat_W[j], force_N=force_N[j], frequency_Hz=j*frequency_Hz,
                                orders=[grid["path_order"]]*2, **material)["joint"]

        result = guided_coating(**coating, weights=np.outer(weights, weights).ravel()/4,
                                temperature_K=bath_K+sample("front_dc_K"),
                                temperature_peak_K=sample("front_peak_K"),
                                opd_m=np.real(path(0)), opd_peak_m=path(1))
        def pair(z):
            return [z.real, z.imag]
        row.update(status="computed", carrier=pair(result["carrier"]))
        for sign in ("positive", "negative"):
            row[sign] = {key: pair(v) for key, v in result[sign].items()}
        return row

    low = calculate(coarse)
    high = calculate({k: 2*v for k, v in coarse.items()})
    study.update(coarse=low, fine=high)
    for status in ("out_of_range", "unresolved_range"):
        if any(row["status"] == status for row in (low, high)):
            return dict(study, status=status)
    changes, failed = {}, []
    for key in ("carrier", "positive", "negative"):
        def amplitude(row):
            return complex(*(row[key] if key == "carrier" else row[key]["total"]))
        value = amplitude(high)
        changes[key] = abs(amplitude(low)-value)
        if changes[key] > limits["absolute"]+limits["relative"]*abs(value):
            failed.append(key)
    return dict(study, status="unresolved" if failed else "within_limits", changes=changes, failed=failed)


if __name__ == "__main__":
    print(json.dumps(compare(**json.load(sys.stdin)), allow_nan=False))
