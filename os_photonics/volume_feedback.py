"""Fixed-geometry, steady volumetric thermo-optics with OS Physics."""
from copy import deepcopy
import json
import math

from . import solve


def steady_volume(case, *, thermal_solve=None):
    """Update each optical index from cell-average temperatures in kelvin."""
    if thermal_solve is None:
        from os_physics import solve as thermal_solve

    case = deepcopy(case)
    optical, grid = case["optical"], case["grid"]
    device = optical["device"]
    sphere = device.get("sphere")
    if sphere is not None and ("site_indices" in sphere or "cells" in device):
        raise ValueError("start from one sphere reference material")
    base = [] if sphere is not None else device["cells"]
    reference = case["reference_K"]
    lo, hi = case["valid_K"]
    tol, steps = case["tolerance_K"], case["max_steps"]
    relaxation = case.get("relaxation", 1)
    atol = case["power_tolerance_W"]
    if not (0 < lo <= reference <= hi < math.inf and 0 < tol < math.inf
            and 0 < relaxation <= 1 and 0 <= atol < math.inf
            and type(steps) is int and steps > 0):
        raise ValueError("invalid volume feedback controls")
    if set(grid) - {"shape", "frame", "origin_m", "spacing_m", "faces", "k_W_mK"}:
        raise ValueError("unsupported grid option or additional thermal source")
    if any("flux_W_m2" in face for face in grid["faces"].values()):
        raise ValueError("use temperature or convection boundaries only")
    history = []
    temps = [reference]*len(base)
    for step in range(steps):
        cells = []
        for cell, temperature in zip(base, temps):
            n, k = cell["n"]
            dt = temperature - reference
            cells.append(dict(ijk=cell["ijk"], n=[
                n+dt*cell["dn_dK"], k+dt*cell["dk_dK"]]))
        if sphere is None:
            trial = dict(device, cells=cells)
        elif not base:
            trial = device
        else:
            trial = dict(device, sphere=dict(sphere, site_indices=cells))
        request = dict(task="volumegrid", grid=grid, weights=True,
                       optical=dict(optical, device=trial))
        mapped = solve(request)["result"]
        if mapped["status"] != "mapped":
            return dict(status=mapped["status"], history=history, mapping=mapped, input=case)
        if sphere is not None:
            if not base:
                base = [dict(sphere, ijk=idx) for idx in mapped["source_ijk"]]
                cells = base
                temps = [reference]*len(base)
            if mapped["source_ijk"] != [c["ijk"] for c in base]:
                raise ValueError("sphere material support changed")
        receiver = dict(mapped["grid"], faces=grid["faces"], k_W_mK=grid["k_W_mK"])
        thermal = thermal_solve(dict(kind="thermal", grid=receiver))
        geometry = thermal["grid"]
        if any(geometry[k] != grid[k] for k in ("shape", "frame", "spacing_m", "origin_m")):
            raise ValueError("receiver grid changed")
        field = thermal["temperature_K"]
        if len(field) != math.prod(grid["shape"]) or not all(lo <= t <= hi for t in field):
            raise ValueError("temperature outside declared optical range or wrong size")
        imbalance = mapped["total_W"] - math.fsum(thermal["environment_W"])
        if not math.isfinite(imbalance) or abs(imbalance) > atol:
            raise ValueError("thermal power balance exceeds tolerance")
        updated = []
        for row in mapped["transfer"]:
            weight = math.fsum(f for _, f in row)
            if abs(weight-1) > 1e-10:
                raise ValueError("incomplete voxel temperature coverage")
            updated.append(math.fsum(field[i]*f for i, f in row)/weight)
        residual = max(abs(a-b) for a, b in zip(temps, updated))
        history.append(dict(step=step, residual_K=residual, imbalance_W=imbalance,
                            absorbed_W=mapped["total_W"], shift_m=mapped["shift_m"]))
        if residual <= tol or step+1 == steps:
            return dict(status="converged" if residual <= tol else "unresolved",
                        input=case, history=history, optical_temperature_K=temps,
                        returned_temperature_K=updated, thermal_temperature_K=field,
                        indices=[c["n"] for c in cells], mapping=mapped)
        temps = [a+relaxation*(b-a) for a, b in zip(temps, updated)]


if __name__ == "__main__":
    import sys

    print(json.dumps(steady_volume(json.load(sys.stdin)), allow_nan=False))
