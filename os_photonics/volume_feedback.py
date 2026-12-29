"""Fixed-geometry, steady volumetric thermo-optics with OS Physics."""
from bisect import bisect_right
from copy import deepcopy
import json
import math

from . import solve


def _planes(spec, wavelength, lo, hi):
    planes = spec["planes"]
    ts = [p["temperature_K"] for p in planes]
    if not ts or ts[0] > lo or ts[-1] < hi:
        raise ValueError("thermal index must span valid_K")
    # Validate the standard temperature contract, then evaluate each
    # spectral plane once at the device wavelength.
    requests = [dict(task="materials", wavelengths_nm=[wavelength], material=material)
                for material in [dict(model="temperature", thermal_index=spec, temperature_K=lo),
                                 *(p["material"] for p in planes)]]
    samples = [r["result"]["samples"][0]["index"] for r in solve(requests)[1:]]

    def at(t):
        if not lo <= t <= hi:
            raise ValueError("temperature outside declared material range")
        j = min(len(ts)-1, bisect_right(ts,t))
        f = (t-ts[j-1])/(ts[j]-ts[j-1])
        return [(1-f)*x+f*y for x,y in zip(samples[j-1], samples[j])]
    return at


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
    subgrid = optical.get("octant_heat", False)
    if any("n_octants" in c for c in base):
        raise ValueError("use octant_laws for child temperature feedback")
    if not subgrid and any("octant_laws" in c for c in base):
        raise ValueError("octant_laws require octant_heat")
    if subgrid:
        if sphere is not None or device.get("task")!="cubewave" or not device.get("refine_ijk"):
            raise ValueError("octant feedback needs refined cubes")
        parents = base
        base, groups, expected, layout = [], [], [], []
        for i,parent in enumerate(parents):
            split = parent["ijk"] in device["refine_ijk"]
            laws = parent.get("octant_laws")
            if "octant_laws" in parent:
                if (not split or not isinstance(laws, list) or len(laws) != 8 or
                        any(k in parent for k in ("n", "dn_dK", "dk_dK", "thermal_index"))):
                    raise ValueError("use eight child laws alone on a refined cube")
                for law in laws:
                    if not isinstance(law, dict) or set(law) not in (
                            {"n", "dn_dK", "dk_dK"}, {"thermal_index"}):
                        raise ValueError("expected a linear or tabulated child law")
            for j in range(8):
                bits = [j>>2,(j>>1)&1,j&1]
                expected.append([2*x+b for x,b in zip(parent["ijk"],bits)])
                if j==0 or split:
                    base.append(parent if laws is None else dict(laws[j], ijk=parent['ijk']))
                    groups.append([])
                    layout.append(dict(ijk=parent["ijk"],octant=bits if split else None))
                groups[-1].append(8*i+j)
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
    if sphere is not None and "thermal_index" in sphere:
        raise ValueError("temperature planes require explicit full cubes")
    tables = {}
    profiles = {}
    for i,cell in enumerate(base):
        if "thermal_index" not in cell:
            continue
        if any(name in cell for name in ("n","dn_dK","dk_dK")):
            raise ValueError("use temperature planes or a linear law per cube")
        spec = cell["thermal_index"]
        key = json.dumps(spec,sort_keys=True,allow_nan=False)
        if key not in tables:
            tables[key] = _planes(spec,device["wavelength_nm"],lo,hi)
        profiles[i] = tables[key]
    history = []
    temps = [reference]*len(base)
    for step in range(steps):
        cells = []
        for i,(cell, temperature) in enumerate(zip(base, temps)):
            if i in profiles:
                cells.append(dict(ijk=cell["ijk"],n=profiles[i](temperature)))
                continue
            n, k = cell["n"]
            dt = temperature - reference
            cells.append(dict(ijk=cell["ijk"], n=[
                n+dt*cell["dn_dK"], k+dt*cell["dk_dK"]]))
        if subgrid:
            packed = []
            for cell,key in zip(cells,layout):
                if key["octant"] is None:
                    packed.append(cell)
                else:
                    if key["octant"]==[0,0,0]:
                        packed.append(dict(ijk=cell["ijk"],n_octants=[]))
                    packed[-1]["n_octants"].append(cell["n"])
            trial = dict(device,cells=packed)
        elif sphere is None:
            trial = dict(device, cells=cells)
        elif not base:
            trial = device
        else:
            trial = dict(device, sphere=dict(sphere, site_indices=cells))
        request = dict(task="volumegrid", grid=grid, weights=True, rotate=case.get('rotate', False),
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
        updated, spread = [], []
        rows, powers = mapped["transfer"], mapped["source_power_W"]
        extra = {}
        if subgrid:
            if mapped["source_ijk"]!=expected:
                raise ValueError("unexpected octant order")
            # Only unsplit cells average eight equal-volume temperature rows.
            rows = [[(i,f/len(group)) for j in group for i,f in rows[j]] for group in groups]
            powers = [math.fsum(powers[j] for j in group) for group in groups]
            extra = dict(optical_sites=layout,transfer_groups=groups,site_power_W=powers)
        if not len(rows)==len(powers)==len(temps):
            raise ValueError("temperature and optical site counts disagree")
        for row in rows:
            weight = math.fsum(f for _, f in row)
            if abs(weight-1) > 1e-10:
                raise ValueError("incomplete voxel temperature coverage")
            mean = math.fsum(field[i]*f for i, f in row)/weight
            updated.append(mean)
            spread.append(math.sqrt(math.fsum((field[i]-mean)**2*f for i, f in row)/weight))
        # Check the transpose pairing in temperature rise relative to reference.
        # This quantity is in W K, distinct from the thermal power balance.
        pairing = math.fsum(p*(t-reference) for p,t in zip(powers,updated))
        volume = math.prod(grid["spacing_m"])
        pairing -= volume*math.fsum(q*(t-reference) for q,t in
                                    zip(receiver["generation_W_m3"],field))
        residual = max(abs(a-b) for a, b in zip(temps, updated))
        history.append(dict(step=step, pairing_error_W_K=pairing, max_cell_std_K=max(spread), residual_K=residual, imbalance_W=imbalance,
                            absorbed_W=mapped["total_W"], shift_m=mapped["shift_m"]))
        if residual <= tol or step+1 == steps:
            averaging = []
            for i,at in profiles.items():
                row = rows[i]
                weight = math.fsum(f for _,f in row)
                mean_index = at(updated[i])
                local = [(at(field[j]),f) for j,f in row]
                average = [math.fsum(v[k]*f for v,f in local)/weight for k in (0,1)]
                averaging.append(dict(**(layout[i] if subgrid else dict(ijk=base[i]["ijk"])),at_returned_K=mean_index,
                                      averaged_index=average,
                                      difference=[x-y for x,y in zip(average,mean_index)]))
            return dict(index_averaging=averaging,status="converged" if residual <= tol else "unresolved",
                        input=case, history=history, optical_temperature_K=temps,
                        returned_temperature_K=updated, cell_std_K=spread, thermal_temperature_K=field,
                        indices=[c["n"] for c in cells], mapping=mapped,**extra)
        temps = [a+relaxation*(b-a) for a, b in zip(temps, updated)]


if __name__ == "__main__":
    import sys

    print(json.dumps(steady_volume(json.load(sys.stdin)), allow_nan=False))
