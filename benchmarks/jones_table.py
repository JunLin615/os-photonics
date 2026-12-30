"""Transfer across two truncations of the same model. #1110 comment 8234791256."""
import json
import numpy as np
from os_photonics.jones_table import export, solve, KEYS
from os_photonics.jones_split import interval
from jones_imbalance import N, GAIN, profile, nested_basis, nested_weights, axial_forms, SHIFT


def trial(r, w):
    def compute(i):
        saved = nested_basis(radius_nm=r, wavelength_nm=w, core=N, irradiance_W_m2=1000,
                             harmonics={j: profile(j, 1) for j in GAIN},
                             order=13+2*i, radial=24+4*i, polar=22+4*i)
        return axial_forms(channels=nested_weights(expansion=saved, weights=GAIN), degree=2)

    low, high = map(compute, (0, 1))
    errors = {k: np.linalg.norm(high[k]-low[k], ord=2) for k in KEYS}
    record = export(forms=low, radius_nm=r, wavelength_nm=w, irradiance_W_m2=1000,
                    squared_norm=2, source="synthetic five harmonics order 13",
                    budget_source="order 15 minus 13 spectral norms", operator_error=errors)
    table = json.loads(json.dumps(record, allow_nan=False))
    for k in KEYS:
        np.testing.assert_array_equal(np.array(table["forms"][k])@[1, 1j], low[k])
    for band in [[p, p] for p in (0, .25, .5, .75, 1)]+[[.49, .51], [0, 1], [.125, .375]]:
        report = solve(table=table, forward_fraction=band, tolerance=dict(zip(KEYS, SHIFT.tolist())),
                       fraction_tolerance=1e-12)
        for k in KEYS:
            result = report["results"][k]
            bounds = result["interval"]
            fresh = interval(matrix=high[k], squared_norm=2, forward_fraction=band)
            values = [fresh[end]["achieved"] for end in ("minimum", "maximum")]
            result.update(reference=values, covered=bool(bounds and bounds[0] <= min(values)
                                                         and max(values) <= bounds[1]))
        yield report


if __name__ == "__main__":
    for r, w in ((142.08, 532), (161, 488)):
        for row in trial(r, w):
            print(json.dumps(row, allow_nan=False), flush=True)
