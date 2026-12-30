"""Installed coherent strip tolerance from local, real-index line data."""
from fractions import Fraction as F
from math import erf, sqrt


def solve(*, source, lines, target, nominal_nm, slope_nm_mm, centers_mm, radius_mm,
          x_mm, half_height_mm, radius_y_mm, thickness_nm, spatial_panels, order,
          depth_panels, steps, ceiling):
    """Centers are left and right in that order. Incidence and exit are in air."""
    try:
        import numpy as np
    except ModuleNotFoundError as exc:
        if exc.name != "numpy":
            raise
        return dict(status="missing_dependency", package="numpy")
    from .common_plate import gaussian_strip
    from .plate_budget import budget

    ids = [r["id"] for r in lines]
    if (not isinstance(source,str) or not source.strip() or not 2 <= len(lines) <= 8
            or not all(isinstance(k,str) and k.strip() for k in ids)
            or len(set(ids)) != len(ids) or target not in ids or len(centers_mm) != 2
            or not centers_mm[0] < centers_mm[1] or not 0 < half_height_mm < np.inf
            or not 0 < radius_y_mm < np.inf):
        raise ValueError("expected source, unique lines, target and ordered strip geometry")
    capture = erf(sqrt(2)*half_height_mm/radius_y_mm)
    sequence = sorted(lines,key=lambda r:r["id"] != target)
    powers, nominal, pairs = [], [], []
    for row in sequence:
        p, eta = F(row["power_W"]), row["qe"]
        if p <= 0 or not 0 <= eta <= 1:
            raise ValueError("need positive line powers and quantum efficiencies in [0,1]")
        powers.append(p)
        nominal.append(F(row["left"]))
        scale = float(p)*row["wavelength_nm"]*eta*capture
        optics = {k:row[k] for k in ("indices","substrate_n","wavelength_nm","angle_deg","polarization")}
        pairs.append([gaussian_strip(**optics, nominal_nm=nominal_nm, slope_nm_mm=slope_nm_mm,
                                     x_mm=x_mm, centers_mm=[center], radius_mm=radius_mm,
                                     weights=[scale], panels=spatial_panels, order=order)
                      for center in centers_mm])
    result = budget(pairs=pairs, powers=powers, nominal=nominal, thickness_nm=thickness_nm,
                    panels=depth_panels, ceiling=ceiling, steps=steps)
    return dict(result, source=source, model="local_coherent_air_plate", target=target,
                line_order=[row["id"] for row in sequence], thickness_nm=thickness_nm,
                nominal_left_W=str(sum(p*f for p,f in zip(powers,nominal))),
                ceiling=ceiling, score_unit="W nm weighted by QE")


if __name__ == "__main__":
    import json
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
