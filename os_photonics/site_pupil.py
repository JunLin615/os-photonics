"""Project a flat deposition map into an unfolded reflected pupil."""
import json
import math
import sys


def reflected_pupil(batch, *, sites, surface_center_mm, power_W, focal_length_m,
                    x_m, y_m, source):
    """Build a coatedpupil request from one import_batch record."""
    if batch["task"] != "tolerance" or len(batch["scenarios"]) != 1:
        raise ValueError("expected a single deposition batch")
    if any(key in batch for key in ("substrate_thickness_nm", "back_layers", "coherence",
                                    "exit_n", "alpha_power_m_inv")):
        raise ValueError("coatedpupil supports front coatings on semi-infinite substrates only")
    scenario = batch["scenarios"][0]
    if set(scenario) != {"id", "points"} or scenario["id"] != batch["provenance"]["batch"]:
        raise ValueError("use an unmodified import_batch scenario")
    points = scenario["points"]
    ids = [p["id"] for p in points]
    if not source.strip() or len(set(ids)) != len(ids) or set(ids) != set(sites):
        raise ValueError("supply a source and one record per deposition site")
    if len({(p["x_mm"], p["y_mm"]) for p in points}) != len(ids):
        raise ValueError("duplicate optical position")
    angle = batch.get("angle_deg", 0)
    if not abs(angle) < 90:
        raise ValueError("grazing or invalid incidence")
    c = math.cos(math.radians(angle))
    x0, y0 = surface_center_mm
    if not all(map(math.isfinite, (x0, y0))):
        raise ValueError("expected surface center in mm")
    footprint, areas, amplitudes, paths, thickness = [], [], [], [], []
    for p in points:
        item = sites[p["id"]]
        area = item["area_mm2"]
        if not 0 < area < math.inf:
            raise ValueError("expected positive surface patch area")
        footprint.append([-(p["x_mm"]-x0)*c*1e-3, (p["y_mm"]-y0)*1e-3, 0])
        areas.append(area*c*1e-6)
        amplitudes.append(item.get("amplitude", 1))
        paths.append(item["opd_m"])
        if len(p["delta_nm"]) != len(batch["layers"]):
            raise ValueError("missing thickness")
        thickness.append([layer["thickness_nm"]+d
                          for layer, d in zip(batch["layers"], p["delta_nm"])])
    return dict(task="coatedpupil", source=source, frame="bench",
                stack=dict(layers=batch["layers"], substrate_n=batch["substrate_n"],
                           incident_n=batch.get("incident_n", 1)),
                angle_deg=angle, polarization=batch["polarization"],
                wavelength_nm=batch["wavelength_nm"], points_m=footprint,
                area_m2=areas, amplitude=amplitudes, opd_m=paths,
                thickness_nm=thickness, center_m=[0, 0, 0], power_W=power_W,
                focal_length_m=focal_length_m, x_m=x_m, y_m=y_m,
                projection=dict(site_ids=ids, surface_center_mm=surface_center_mm,
                                provenance=batch["provenance"], sites=sites,
                                axes="x along s cross reflected ray, y along s"))


if __name__ == "__main__":
    print(json.dumps(reflected_pupil(**json.load(sys.stdin)), allow_nan=False))
