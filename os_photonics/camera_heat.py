"""Convert signed image-plane flux to registered pixel heat with explicit fractions."""
import json
from math import fsum

from .finite_aperture import _number


def convert(camera, *, source, kind, bands, subpixels=False):
    """Accept a trusted aperture_camera result and uniform fractions at exact wavelengths."""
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
