"""Fixed split versus free Jones extrema. #1110 comment 8234702497."""
import json
import numpy as np
from os_photonics.green_jones import (illuminate, nested_basis, nested_weights, axial_flux,
                                      axial_forms, axial_extrema)
from os_photonics.jones_split import extrema
from jones_nested import profile
from jones_radial_pair import N, SHIFT
from jones_axial_flux import GAIN


def trial(r, w):
    previous = {}
    for i, order in enumerate((13, 15)):
        saved = nested_basis(radius_nm=r, wavelength_nm=w, core=N, irradiance_W_m2=1000,
                             harmonics={j: profile(j, 1) for j in GAIN},
                             order=order, radial=24+4*i, polar=22+4*i)
        channels = nested_weights(expansion=saved, weights=GAIN)
        forms = axial_forms(channels=channels, degree=2)
        free = axial_extrema(forms=forms, squared_norm=2)
        for name, tol in zip(forms, SHIFT):
            for p in (0, .25, .5, .75, 1):
                constrained = extrema(matrix=forms[name], squared_norm=2, forward_fraction=p)
                for k, which in enumerate(("minimum", "maximum")):
                    row = constrained[which]
                    v = row.pop("input_xy")
                    out = illuminate(channels=channels, forward=v[:2], reverse=v[2:], degree=2)
                    actual = axial_flux(radiation=out["radiation"])[name]
                    arm_error = max(abs(np.linalg.norm(v[:2])**2/2-p),
                                    abs(np.linalg.norm(v[2:])**2/2-(1-p)))
                    key = name, p, k
                    if i:
                        drift = abs(actual-previous[key])
                        row.update(shift=drift, resolved=bool(drift <= tol))
                    previous[key] = actual
                    check = abs(actual-row["achieved"])
                    yield dict(row, radius_nm=r, wavelength_nm=w, order=order,
                               name=name, fraction=p, optimum=which, actual=actual,
                               free=free[name]["bounds"][k], arm_error=arm_error,
                               flux_error=check, input_xy=np.column_stack([v.real, v.imag]).tolist(),
                               passed=bool(arm_error <= 1e-12 and check <= tol
                                           and abs(row["signed_gap"]) <= tol))


if __name__ == "__main__":
    for radius, wavelength in ((142.08, 532), (161, 488)):
        for item in trial(radius, wavelength):
            print(json.dumps(item, allow_nan=False), flush=True)
