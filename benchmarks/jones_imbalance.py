"""Forward-share drift at fixed total squared norm. #1110 comment 8234755703."""
import json
import numpy as np
from os_photonics.green_jones import illuminate, nested_basis, nested_weights, axial_flux, axial_forms
from os_photonics.jones_split import interval
from jones_nested import profile
from jones_radial_pair import N, SHIFT, CAP
from jones_axial_flux import GAIN


def setup(r, w, i):
    basis = nested_basis(radius_nm=r, wavelength_nm=w, core=N, irradiance_W_m2=1000,
                         harmonics={j: profile(j, 1) for j in GAIN},
                         order=13+2*i, radial=24+4*i, polar=22+4*i)
    channels = nested_weights(expansion=basis, weights=GAIN)
    return channels, axial_forms(channels=channels, degree=2)["axial_N"]


def evaluate(models, radius, reference=None):
    values, results = [], []
    for channels, matrix in models:
        ends = interval(matrix=matrix, squared_norm=2,
                        forward_fraction=[.5-radius, .5+radius])
        values.append([])
        for name in ("minimum", "maximum"):
            row = ends[name]
            v = row.pop("input_xy")
            out = illuminate(channels=channels, forward=v[:2], reverse=v[2:], degree=2)
            flux = axial_flux(radiation=out["radiation"])["axial_N"]
            error = abs(np.linalg.norm(v[:2])**2/2-row["fraction"])
            row.update(arm_error=error, flux_error_N=abs(flux-row["achieved"]),
                       input_xy=np.column_stack([v.real, v.imag]).tolist())
            values[-1].append(flux)
        results.append(ends)
    shift = max(abs(np.subtract(*values)))
    solved = shift <= SHIFT[0] and all(
        e["arm_error"] <= 1e-12 and max(e["flux_error_N"], abs(e["signed_gap"])) <= SHIFT[0]
        for item in results for e in item.values())
    change = np.zeros(2) if reference is None else abs(np.subtract(values[-1], reference))
    ref = np.array(values[-1] if reference is None else reference)
    stable = np.all((change <= CAP[0]) & (change <= .05*abs(ref)))
    return dict(radius=radius, endpoints_N=values, shift_N=shift, solutions=results,
                change_N=change.tolist(), status=("stable" if stable else "outside") if solved else "unresolved")


def trial(r, w):
    models = [setup(r, w, i) for i in (0, 1)]
    initial = evaluate(models, 0)
    samples = [initial]
    ref = initial["endpoints_N"][-1]
    for radius in (1e-6, 1e-5, 1e-4, 1e-3, .01, .5):
        samples.append(evaluate(models, radius, ref))
    if initial["status"] != "stable" or samples[-1]["status"] != "outside":
        return dict(samples=samples, bracket=None)
    lo, hi = 0, .5
    for _ in range(20):
        mid = (lo+hi)/2
        item = evaluate(models, mid, ref)
        samples.append(item)
        if item["status"] == "stable":
            lo = mid
        elif item["status"] == "outside":
            hi = mid
        else:
            break
    return dict(samples=samples, bracket=[lo, hi], reached=hi-lo <= 2**-21)


if __name__ == "__main__":
    for r, w in ((142.08, 532), (161, 488)):
        print(json.dumps(dict(radius_nm=r, wavelength_nm=w, **trial(r, w)),
                         allow_nan=False), flush=True)
