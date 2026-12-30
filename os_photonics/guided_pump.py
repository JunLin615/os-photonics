"""Offline optical pump to thermally loaded coating return comparison."""
import json
import sys
from math import fsum, isfinite, prod

from . import solve
from .film_loads import _finite, _vector
from .guided_projection import projected_return


def example():
    from .utilities import guide

    case = guide("guided_return")["example"]
    del case["heat_W"]
    return dict(case, source="Synthetic absorbing film and independent pressure",
                incident_W=[.040, .032], pump=dict(wavelength_nm=532., n=[2.1, .08], substrate_n=1.52),
                cap=dict(conductivity_W_mK=1.5, capacity_J_m3K=1.7e6, contact_m2K_W=1e-7),
                coarse=dict(bins=8, slices=8, order=64, quadrature=8))


def compare(*, source, size_m, pump_m, probe_m, frequency_Hz, incident_W, force_N,
            bath_K, material, coating, pump, cap, coarse, limits):
    """Compare coupled and isolated refinements for a single absorbing film."""
    if (not isinstance(source, str) or not source.strip() or not _vector(size_m, 3)
            or min(size_m) <= 0 or not _vector(incident_W, 2) or not _vector(force_N, 2)
            or incident_W[0] < abs(incident_W[1]) or not _finite(frequency_Hz) or frequency_Hz <= 0
            or set(coarse) != {"bins", "slices", "order", "quadrature"}
            or any(type(x) is not int or x < 1 for x in coarse.values())
            or set(limits) != {"absolute", "relative"}
            or not all(_finite(x) and x >= 0 for x in limits.values())):
        raise ValueError("check study name, geometry, powers, drives, grid and limits")
    for rect in (pump_m, probe_m):
        if (not isinstance(rect, (list, tuple)) or len(rect) != 2
                or any(not _vector(p, 2) or not 0 <= p[0] < p[1] <= length
                       for p, length in zip(rect, size_m))):
            raise ValueError("require illuminated and probe rectangles on the support")
    if (set(material) != {"E_Pa", "nu", "alpha_per_K", "density_kg_m3", "mass_per_s",
                          "conductivity_W_mK", "capacity_J_m3K"}
            or set(cap) != {"conductivity_W_mK", "capacity_J_m3K", "contact_m2K_W"}
            or set(pump) != {"wavelength_nm", "substrate_n", "n"} or not _vector(pump["n"], 2)
            or min(pump["n"]) <= 0
            or set(coating) != {"wavelength_nm", "substrate_n", "reference_K", "valid_K", "layers"}
            or len(coating["layers"]) != 1 or not _vector(coating["valid_K"], 2)
            or not _finite(bath_K) or not 0 < coating["valid_K"][0] <= bath_K <= coating["valid_K"][1]):
        raise ValueError("require a single absorbing pump layer, thermal cap, probe and bath")
    layer = coating["layers"][0]
    d = layer["thickness_nm"]
    if (not all(_finite(x) and x > 0 for x in (d, pump["wavelength_nm"], pump["substrate_n"],
                cap["conductivity_W_mK"], cap["capacity_J_m3K"], material["conductivity_W_mK"]))
            or not _finite(cap["contact_m2K_W"]) or cap["contact_m2K_W"] < 0):
        raise ValueError("check pump and thermal constants")

    study = dict(source=source, frequency_Hz=frequency_Hz, limits=limits)
    counts = sorted({1, coarse["bins"], 2*coarse["bins"]})
    try:
        import numpy  # Check optional dependency before requesting optical data.
        runs = solve([dict(task="filmports", incident_n=1., polarization="s", angle_deg=0.,
                           substrate_n=pump["substrate_n"], wavelength_nm=pump["wavelength_nm"],
                           incident=[[1, 0], [0, 0]], layers=[dict(n=pump["n"], thickness_nm=d/n)]*n)
                      for n in counts])
    except (ImportError, FileNotFoundError) as exc:
        return dict(study, status="unsupported", reason="Install NumPy and Node", detail=str(exc))
    bins = {}
    for n, row in zip(counts, runs):
        out = row["result"]
        powers = out["layer_W_m"]
        a = fsum(powers)
        if (not out["passive"] or min(powers) < 0 or not 0 < a <= 1
                or abs(out["balance_error_W_m"]) > 1e-10 or abs(a-bins.get(1, [a])[0]) > 1e-10):
            return dict(study, status="unresolved", reason="pump absorption", bins=n)
        bins[n] = powers

    heat = [bins[1][0]*x for x in incident_W]
    area = prod(b-a for a, b in pump_m)
    rz = size_m[2]/material["conductivity_W_mK"]
    rc = cap["contact_m2K_W"]+d*1e-9/cap["conductivity_W_mK"]
    low = heat[0]*rz/prod(size_m[:2])
    high = (heat[0]+abs(heat[1]))*(rz+rc)/area
    if not isfinite(high):
        raise ValueError("nonfinite temperature estimate")
    study.update(heat_W=heat, absorbed_fractions={str(k): v for k, v in bins.items()},
                 peak_rise_K=[low, high])
    if bath_K+high > coating["valid_K"][1]:
        return dict(study, status="out_of_range" if bath_K+low > coating["valid_K"][1]
                    else "unresolved_range")

    def calculate(grid):
        count, slices = grid["bins"], grid["slices"]
        total = fsum(bins[count])
        fractions = [p/total for p in bins[count]]
        patch = dict(material, size_m=size_m, pump_m=pump_m, frequency_Hz=frequency_Hz,
                     orders=[grid["order"]]*2, thermal_cap=dict(cap, thickness_m=d*1e-9,
                     slices=slices, source_fractions=fractions))
        film = dict(coating, layers=[dict(layer, thickness_nm=d/slices)]*slices)
        r = projected_return(patch=patch, coating=film, heat_W=heat, force_N=force_N,
                             bath_K=bath_K, probe_m=probe_m, quadrature=grid["quadrature"])
        def pair(z):
            return [z.real, z.imag]
        row = dict(grid=grid, carrier=pair(r["raw"]["carrier"]))
        for method in ("raw", "corrected"):
            row[method] = {s: {k: pair(v) for k, v in r[method][s].items()}
                           for s in ("positive", "negative")}
        return row

    def signals(row):
        yield "carrier", complex(*row["carrier"])
        for sign, fields in row["corrected"].items():
            for k, value in fields.items():
                yield sign+"."+k, complex(*value)

    base = calculate(coarse)
    initial = dict(signals(base))
    changes, failed, refined = {}, [], {}
    for key in (*coarse, "all"):
        row = calculate({k: v*2 if key in (k, "all") else v for k, v in coarse.items()})
        refined[key] = row
        changes[key] = {}
        for name, z in signals(row):
            delta = abs(z-initial[name])
            changes[key][name] = delta
            if delta > limits["absolute"]+limits["relative"]*abs(z):
                failed.append([key, name])
    return dict(study, status="unresolved" if failed else "within_limits",
                coarse=base, refined=refined, changes=changes, failed=failed)


if __name__ == "__main__":
    result = example() if sys.argv[1:] == ["--example"] else compare(**json.load(sys.stdin))
    print(json.dumps(result, allow_nan=False))
