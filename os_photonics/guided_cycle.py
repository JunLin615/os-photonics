"""Offline comparison of two depth grids with periodic thermal error bounds."""
import argparse
import json
import sys

from .film_loads import _finite
from .guided_periodic import periodic
from .guided_sideband_bound import sideband_bound


def example():
    from .guided_pump import example as pump_example

    data = pump_example()
    common = dict(reference_K=300., valid_K=[300., 320.])
    probe = dict(data["coating"], **common,
                 layers=[dict(data["coating"]["layers"][0], expansion_per_K=0.)])
    return dict(source="Synthetic full-face periodic heater", bath_K=300.,
                frequency_Hz=1.75*1e3**.5/4e-4, incident_W=.2, peak_W=.12,
                pump=dict(data["pump"], **common, thickness_nm=101., dn_dK=-.003, dk_dK=.004),
                coating=probe, thermal=dict(area_m2=1e-8, height_m=1e-4, count=4,
                                           cap=dict(data["cap"], thickness_m=101e-9),
                                           conductivity_W_mK=100., capacity_J_m3K=1e6),
                mechanics={k: data["material"][k] for k in
                           ("E_Pa", "nu", "mass_per_s", "alpha_per_K", "density_kg_m3")},
                solve=dict(order=12, phases=64, steps=200, tolerance_K=1e-10),
                bound=dict(subdivisions=4, phases=512, radius_K=.01, samples=512,
                           pump_strip=.1, strip=.1, orders=[1, -1, 2, -2]),
                relative=.01, absolute=1e-11)


def _compare(a, b, relative, absolute):
    distance = abs(complex(*a["field"])-complex(*b["field"]))
    uncertainty = a["error"]+b["error"]
    difference = [max(0., distance-uncertainty), distance+uncertainty]
    ref = abs(complex(*b["field"]))
    gate = [absolute+relative*max(0., ref-b["error"]), absolute+relative*(ref+b["error"])]
    status = "unresolved"
    if difference[1] <= gate[0]:
        status = "within"
    elif difference[0] > gate[1]:
        status = "different"
    return dict(order=a["order"], status=status, difference=difference, gate=gate)


def compare(*, source, thermal, mechanics, pump, coating, incident_W, peak_W, bath_K,
            frequency_Hz, solve, bound, relative, absolute):
    """Compare the supplied grid with twice the number of equal film cells."""
    if (not isinstance(source, str) or not source.strip()
            or not all(_finite(v) and v >= 0 for v in (absolute, relative))
            or set(solve) != {"order", "phases", "steps", "tolerance_K"}
            or set(bound) != {"subdivisions", "phases", "radius_K", "samples", "pump_strip", "strip", "orders"}):
        raise ValueError("check source, limits, solver and bound settings")
    shared = dict(pump=pump, coating=coating, incident_W=incident_W, peak_W=peak_W,
                  bath_K=bath_K, frequency_Hz=frequency_Hz)
    result = dict(source=source, grids=[], status="unresolved", relative=relative, absolute=absolute,
                  convention="normal incidence from vacuum, reflected E, exp(+i m Omega t)",
                  scope="two cell models, excludes rounding and continuum depth error")
    for factor in (1, 2):
        grid = dict(thermal, count=thermal["count"]*factor)
        p = periodic(**shared, thermal=grid, **mechanics, **solve)
        row = dict(count=grid["count"], status=p["status"], stage=p.get("stage", "iteration"),
                   steps=p.get("steps"), residual_K=p.get("residual_K"))
        result["grids"].append(row)
        if p["status"] != "computed":
            return result
        r = sideband_bound(**shared, thermal=grid, mechanics=mechanics, power_W=p["power_W"], **bound)
        row.update(status=r["status"], stage="bound")
        if r["status"] != "bounded":
            row["detail"] = r.get("stage", r.get("feedback", {}).get("status"))
            return result
        row.update(temperature_error_K=r["temperature_error_K"], index_error=r["index_error"],
                   motion_error=r["motion_error"], bands=[
                       dict(order=m, field=[z.real, z.imag], alias_error=alias, error=err)
                       for m, z, alias, err in zip(r["orders"], r["field"], r["alias_error"], r["error"])])
    left, right = result["grids"]
    bands = [_compare(a, b, relative, absolute) for a, b in zip(left["bands"], right["bands"])]
    statuses = {v["status"] for v in bands}
    status = "different" if "different" in statuses else "within" if statuses == {"within"} else "unresolved"
    return dict(result, bands=bands, status=status)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true")
    args = parser.parse_args()
    out = example() if args.example else compare(**json.load(sys.stdin))
    print(json.dumps(out, allow_nan=False))
