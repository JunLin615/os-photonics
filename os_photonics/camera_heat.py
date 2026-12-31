"""Convert signed image-plane flux to registered pixel heat with explicit fractions."""
import json
from math import fsum

from .finite_aperture import _number


def _bands(source, kind, bands):
    if (not isinstance(source, str) or not source.strip() or kind not in ("measured", "synthetic", "fitted")
            or not isinstance(bands, list)):
        raise ValueError("declare conversion source, kind and spectral fractions")
    lookup = {}
    for band in bands:
        if set(band) != {"wavelength_nm", "absorptance", "heat_fraction"}:
            raise ValueError("expected wavelength_nm, absorptance and heat_fraction")
        w = band["wavelength_nm"]
        if (not _number(w) or w <= 0 or w in lookup or
                any(not _number(band[k]) or not 0 <= band[k] <= 1 for k in ("absorptance","heat_fraction"))):
            raise ValueError("expected distinct positive wavelengths and fractions in [0,1]")
        lookup[w] = band
    return lookup


def convert(camera, *, source, kind, bands, subpixels=False):
    """Accept a trusted aperture_camera result and uniform fractions at exact wavelengths."""
    lookup = _bands(source, kind, bands)
    g = camera["geometry"]
    frame = g["frame"]
    u, v = frame["u"], frame["v"]
    rows, cols = g["shape"]
    points, absorbed, watts, excluded = [], [], [], []
    missing = [m["id"] for m in camera["modes"] if m["wavelength_nm"] not in lookup]
    if type(subpixels) is not bool:
        raise ValueError("subpixels must be boolean")
    detectors = [m["path"]["steps"][-1]["detector"] for m in camera["modes"]]
    n = detectors[0]["fine_samples_per_axis"] if subpixels else 1
    if subpixels and any("subpixel_W" not in d or d["fine_samples_per_axis"] != n for d in detectors):
        raise ValueError("save subpixels with matching samples_per_axis for all modes")

    def deposit(j, i, b, a):
        x = g["center_nm"][0]+(i-(cols-1)/2)*g["pitch_nm"][0]+((a+.5)/n-.5)*g["active_nm"][0]
        y = g["center_nm"][1]+(j-(rows-1)/2)*g["pitch_nm"][1]+((b+.5)/n-.5)*g["active_nm"][1]
        points.append([(o+x*p+y*q)*1e-9 for o,p,q in zip(frame["origin_nm"],u,v)])
        parts, local = [], []
        for mode, d in zip(camera["modes"], detectors):
            power = d["subpixel_W"][j][i][b][a] if subpixels else d["pixel_W"][j][i]
            band = lookup.get(mode["wavelength_nm"])
            if power < 0 or band is None:
                entry = dict(row=j, column=i, mode=mode["id"], signed_W=power,
                             missing_band=band is None, backflow=power < 0)
                if subpixels:
                    entry.update(subrow=b, subcolumn=a)
                excluded.append(entry)
                continue
            parts.append(power*band["absorptance"])
            local.append(parts[-1]*band["heat_fraction"])
        watts.append(fsum(local))
        return fsum(parts)

    for j in range(rows):
        for i in range(cols):
            absorbed.append(fsum(deposit(j,i,b,a) for b in range(n) for a in range(n)))
    edges = [[s*length*1e-9/n for s in axis] for axis,length in zip((u,v),g["active_nm"])]
    transfer = dict(frame="bench", source=source, points_m=points, power_W=watts,
                    total_W=fsum(watts), cell_edges_m=edges)
    result = dict(source=source, kind=kind, bands=bands, optical_source=camera["source"],
                  status="partial" if excluded else "covered", missing_modes=missing,
                  excluded=excluded, covered_absorbed_W=fsum(absorbed),
                  covered_pixel_absorbed_W=absorbed, covered_heat=transfer,
                  heat=None if excluded else transfer)
    if subpixels:
        result["footprint_shape"] = [rows, cols, n, n]
    json.dumps(result, allow_nan=False)
    return result


def return_pose(case, *, conversion, nodes_m, triangles, displacement_m, mesh_frame,
                source, tolerance_m, max_residual_m, observations, criterion=None):
    """Fit a sampled rigid pose via OS Physics, then repeat propagation in that pose."""
    from copy import deepcopy
    from math import hypot
    from os_physics import solve as physics
    from .aperture_camera import solve

    if not _number(max_residual_m) or max_residual_m < 0:
        raise ValueError("declare the maximum accepted displacement residual in metres")
    cold = solve(**case)
    load = convert(cold, **conversion)
    points = load["covered_heat"]["points_m"]
    surface = physics(dict(kind="transfer", operation="surface", mesh_frame=mesh_frame,
                           nodes_m=nodes_m, triangles=triangles, displacement_m=displacement_m,
                           frame="bench", source=source, points_m=points, tolerance_m=tolerance_m))
    result = dict(status="unresolved", surface=surface, max_residual_m=max_residual_m,
                  reference=cold, reference_heat=load)
    if surface["uncovered_indices"]:
        return dict(result, reason="missing_displacement")
    if "pose" not in surface:
        return dict(result, reason="insufficient_span")
    pose = surface["pose"]
    result["peak_residual_m"] = max(hypot(*r) for r in pose["residual_m"])
    if result["peak_residual_m"] > max_residual_m:
        return dict(result, reason="nonrigid")

    def rotate(v):
        return [fsum(a*b for a,b in zip(row,v)) for row in pose["rotation"]]

    frame = cold["geometry"]["frame"]
    origin = [x+1e9*d for x,d in zip(rotate(frame["origin_nm"]), pose["translation_m"])]
    moved = dict(origin_nm=origin, u=rotate(frame["u"]), v=rotate(frame["v"]))
    request = deepcopy(case)
    for mode in request["modes"]:
        mode["path"]["steps"][-1]["frame"] = moved
    request.update(observations=observations, criterion=criterion)
    camera = solve(**request)
    return dict(result, status="propagated", moved_case=request, camera=camera,
                converted=convert(camera, **conversion))


def return_surface(case, *, conversion, nodes_m, triangles, displacement_m, mesh_frame,
                   source, tolerance_m, temperature_K=None, shadow_clearance_m=None, blocker=None, reflectors=None):
    """Sample the vector field at moved cell centers with oriented area from four corners."""
    from copy import deepcopy
    from os_physics import solve as physics
    from .aperture_path import _basis, _dot, _path
    from .aperture_camera import solve

    if conversion.get("subpixels") is not True:
        raise ValueError("save and use subpixels for displaced quadrature")
    cold = solve(**case)
    load = convert(cold, **conversion)
    heat = load["covered_heat"]
    u,v = heat["cell_edges_m"]
    queries = []
    for point in heat["points_m"]:
        queries.append(point)
        for a,b in ((-1,-1),(1,-1),(1,1),(-1,1)):
            queries.append([x+(a*y+b*z)/2 for x,y,z in zip(point,u,v)])
    surface = physics(dict(kind="transfer", operation="surface", mesh_frame=mesh_frame,
                           nodes_m=nodes_m, triangles=triangles, displacement_m=displacement_m,
                           frame="bench", source=source, temperature_K=temperature_K, points_m=queries, tolerance_m=tolerance_m))
    result = dict(status="unresolved", surface=surface, reference=cold, reference_heat=load)
    if surface["uncovered_indices"]:
        return dict(result, reason="missing_displacement")
    frame = cold["geometry"]["frame"]
    basis = _basis(frame)

    def cross(x,y):
        return [x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3)]

    def diff(a,b):
        return [x-y for x,y in zip(a,b)]

    areas, locations = [], []
    for k in range(0,len(queries),5):
        center,a,b,c,d = surface["deformed_m"][k:k+5]
        area = [s/2 for s in cross(diff(c,a),diff(d,b))]
        if _dot(area,area) == 0:
            return dict(result, reason="collapsed_cell")
        areas.append(area)
        locations.append([_dot(diff([x*1e9 for x in center],frame["origin_nm"]),axis)
                          for axis in basis])

    # Keep the thermal footprint in the initial material coordinates.
    if blocker is not None:
        from ._blocker import samples, deposit, combine
        if (not isinstance(blocker,dict) or shadow_clearance_m is None or shadow_clearance_m <= 0
                or set(blocker) != {"source","kind","bands","indices","subdivisions"}):
            raise ValueError("supply positive clearance and blocker fractions, indices, subdivisions")
        bands = _bands(blocker["source"],blocker["kind"],blocker["bands"])
        grid_faces = list(samples(blocker,nodes_m,triangles,displacement_m,frame))
        blocker_modes = []
    facets = []
    if reflectors is not None:
        if set(reflectors) != {m["id"] for m in cold["modes"]}:
            raise ValueError("supply one reflector per mode")
        if blocker is not None:
            # Convert the final chart back to bench coordinates for mutual propagation.
            for _,_,point,vector in grid_faces:
                center = [o+_dot(point,col) for o,col in zip(frame["origin_nm"],zip(*basis))]
                facets.append((center,[_dot(vector,col) for col in zip(*basis)]))
        from ._sensor_surface import reflect
        sensor_bands = _bands(conversion["source"],conversion["kind"],conversion["bands"])
        result["returns"] = {}
        mesh = None if shadow_clearance_m is None else dict(
            nodes_m=nodes_m,triangles=triangles,displacement_m=displacement_m,
            clearance_m=shadow_clearance_m)
    moved = deepcopy(cold)
    modes = []
    for drive,record in zip(case["modes"],moved["modes"]):
        extra = {}
        if reflectors is not None:
            band = sensor_bands.get(record["wavelength_nm"],{})
            lip = bands.get(record["wavelength_nm"],{}) if facets else {}
            response = reflect(drive["path"],reflectors[record["id"]],surface,areas,
                               band.get("absorptance",0),mesh,facets,lip.get("absorptance",0))
            result["returns"][record["id"]] = response
            if response["status"] != "converged":
                return dict(result,reason="reflection_limit")
            contributions = [obs["midpoint_W"] for obs in response["sensor_incident"]]
            if facets:
                powers = [obs["midpoint_W"] for obs in response["blocker_incident"]]
                blocker_modes.append(dict(id=record["id"],wavelength_nm=record["wavelength_nm"],
                                          signed_W=powers,total_W=fsum(powers)))
        else:
            capture = []
            _path(**drive["path"],capture=capture.append)
            visible = None
            if shadow_clearance_m is not None:
                from ._visibility import visibility
                visible,extra["visibility"] = visibility(drive["path"],nodes_m,triangles,
                                                          displacement_m,shadow_clearance_m)
            if blocker is not None:
                blocker_modes.append(deposit(grid_faces,drive["path"],capture[0],nodes_m,triangles,
                                             displacement_m,shadow_clearance_m,record))
            contributions = []
            for point,area in zip(locations,areas):
                values = capture[0](*point,visible=visible)
                flux = cross(values[:3],[h.conjugate() for h in values[3:]])
                contributions.append(_dot([z.real/2 for z in flux],[_dot(area,axis) for axis in basis]))
        data = iter(contributions)
        detector = record["path"]["steps"][-1]["detector"]
        for row in detector["subpixel_W"]:
            for grid in row:
                for line in grid:
                    line[:] = [next(data) for _ in line]
        modes.append(dict(id=record["id"],signed_W=contributions,total_W=fsum(contributions),**extra))
    result.update(status="propagated", area_vectors_m2=areas, modes=modes,
                  material_conversion=convert(moved, **conversion))
    if blocker is not None:
        result["blocker"],result["joint_heat"] = combine(
            blocker,grid_faces,blocker_modes,bands,result["material_conversion"]["heat"])
    if reflectors is not None and any("radiation" in r for r in result["returns"].values()):
        rows = result["returns"].values()
        if not all("radiation" in r for r in rows):
            raise ValueError("request radiation for every mode")
        conversion_report = result["material_conversion"]
        heat = result["joint_heat"] if blocker is not None else conversion_report["heat"]
        budget = {k: fsum(r["radiation"][k] for r in rows)
                  for k in ("drive_W","forward_W","reverse_W","difference_W","screen_loss_W")}
        result["energy"] = dict(budget,status="partial")
        if heat is not None:
            absorbed = conversion_report["covered_absorbed_W"] + result.get("blocker",{}).get("covered_absorbed_W",0)
            result["energy"].update(status="computed",absorbed_W=absorbed,heat_W=heat["total_W"],
                                    nonthermal_W=absorbed-heat["total_W"],
                                    open_residual_W=budget["difference_W"]-absorbed-budget["screen_loss_W"],
                                    unassigned_W=budget["difference_W"]-absorbed)
    json.dumps(result,allow_nan=False)
    return result


def steady(case, *, conversion, assembly, max_iterations, tolerance_W, shadow_clearance_m=None, blocker=None, reflectors=None):
    """Iterate reference-footprint watts through static Physics assembly and sensor motion."""
    from os_physics import solve as physics
    from .aperture_camera import solve

    required = {"structure","triangles","observe","reference_K","conductivity_W_mK",
                "fixed_K","tolerance_m"}
    if (set(assembly) != required or type(max_iterations) is not int or max_iterations <= 0
            or not _number(tolerance_W) or tolerance_W < 0 or conversion.get("subpixels") is not True):
        raise ValueError("expected static assembly, saved subpixels, iterations and heat tolerance")
    reference = convert(solve(**case), **conversion)
    history = []
    result = dict(status="unresolved", history=history, tolerance_W=tolerance_W,
                  reference=reference)
    load = reference["heat"]
    if load is None and blocker is None and reflectors is None:
        return dict(result, reason="incomplete_reference")
    structure = assembly["structure"]
    if blocker is not None or reflectors is not None:
        nodes = structure["nodes_m"]
        initial = return_surface(case, conversion=conversion, nodes_m=nodes,
                                 triangles=assembly["triangles"], mesh_frame=structure["frame"],
                                 displacement_m=[[0.,0.,0.]]*len(nodes), source="cold geometry",
                                 shadow_clearance_m=shadow_clearance_m, blocker=blocker, reflectors=reflectors,
                                 tolerance_m=assembly["tolerance_m"])
        result["initial"] = initial
        load = (initial.get("joint_heat") if blocker is not None else
                initial.get("material_conversion",{}).get("heat"))
        if load is None:
            return dict(result, reason=initial.get("reason","incomplete_initial"))
    for _ in range(max_iterations):
        state = physics(dict(kind="assembly", absorption=load, **assembly))
        optical = return_surface(case, conversion=conversion, nodes_m=structure["nodes_m"],
                                 triangles=assembly["triangles"], mesh_frame=structure["frame"],
                                 displacement_m=state["structure"]["displacement_m"],
                                 temperature_K=state["temperature_K"],
                                 shadow_clearance_m=shadow_clearance_m, blocker=blocker, reflectors=reflectors,
                                 source="static assembly displacement",
                                 tolerance_m=assembly["tolerance_m"])
        result.update(input_heat=load, equilibrium=state, optical=optical)
        if optical["status"] != "propagated":
            return dict(result, reason=optical["reason"])
        updated = optical["joint_heat"] if blocker is not None else optical["material_conversion"]["heat"]
        if updated is None:
            return dict(result, reason="incomplete_return")
        residual = fsum(abs(a-b) for a,b in zip(updated["power_W"],load["power_W"]))
        history.append(dict(input_W=load["total_W"], returned_W=updated["total_W"],
                            residual_W=residual, balance_W=state["balance_W"],
                            peak_K=max(state["temperature_K"])))
        if residual <= tolerance_W:
            return dict(result, status="converged")
        load = updated
    return dict(result, reason="iteration_limit")
