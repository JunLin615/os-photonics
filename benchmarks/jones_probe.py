"""Hermitian calibration probes. #1110 comment 8234843044."""
import json
from itertools import product
import numpy as np
from os_photonics.jones_probe import recover, states
from os_photonics.jones_table import KEYS, export, solve
from os_photonics.green_jones import illuminate, axial_flux
from jones_imbalance import N, GAIN, profile, nested_basis, nested_weights, axial_forms, SHIFT
from os_photonics.jones_split import interval


def setup(r, w, *, reader=False):
    saved = nested_basis(radius_nm=r, wavelength_nm=w, core=N, irradiance_W_m2=1000,
                         harmonics={j: profile(j, 1) for j in GAIN}, order=15, radial=28, polar=26)
    channels = nested_weights(expansion=saved, weights=GAIN)
    true = axial_forms(channels=channels, degree=2)
    probes = states(squared_norm=2)
    held = [np.array(v)*np.sqrt(2)/np.linalg.norm(v) for v in
            ([1, .3j, .2+.1j, -.6j], [.3-.7j, .4+.1j, -.2j, 1])]

    def read(v):
        out = illuminate(channels=channels, forward=v[:2], reverse=v[2:], degree=2)
        return axial_flux(radiation=out["radiation"])

    if reader:
        return held, read
    test = list(map(read, held))
    exact = list(map(read, probes))
    return true, held, test, exact


def trial(r, w, repeats=False):
    true, held, test, exact = setup(r, w)
    ratios = (.25, .5, .875) if repeats else (None,)
    labels = ("offset", "noise", "drift") if repeats else ("zero", "alternating", "common", "outside")
    for scale, label, ratio in product((1, 10), labels, ratios):
        fitted, errors, diagnostics = {}, {}, {}
        offsets = dict(zero=np.zeros(16), alternating=np.tile([.8, -.8], 8),
                       common=np.full(16, .8), outside=np.full(16, 32.),
                       offset=np.full(16, 32.), noise=32+np.tile([.8, -.8], 8),
                       drift=np.full(16, 32.))[label]
        for key, tolerance in zip(KEYS, SHIFT):
            hard = tolerance*scale
            readings = np.array([q[key] for q in exact])+hard*offsets
            repeat = None
            if repeats:
                low_bias = dict(offset=32, noise=32.8, drift=64)[label]
                repeat = [ratio, ratio*exact[0][key]+low_bias*hard, hard]
            a = recover(squared_norm=2, readings=readings, errors=[hard]*16, repeat=repeat)
            matrix, bound = a["matrix"], a["operator_error"]
            fitted[key], errors[key] = matrix, bound
            diff = np.linalg.norm(matrix-true[key], ord=2)
            transfer = np.array([abs(np.vdot(v, matrix@v).real-q[key]) for v, q in zip(held, test)])
            diagnostics[key] = dict(readings=readings.tolist(), error=hard, difference=diff,
                                    matrix_covered=bool(diff <= bound), held_error=transfer.tolist(),
                                    held_covered=(transfer <= 2*bound+tolerance).tolist())
            if repeats:
                diagnostics[key].update(repeat=repeat, bias_interval=a["bias_interval"])
        table = export(forms=fitted, radius_nm=r, wavelength_nm=w, irradiance_W_m2=1000,
                       squared_norm=2, source="synthetic 16 probes", operator_error=errors,
                       budget_source="componentwise hard errors")
        for band in ([.5, .5], [.49, .51], [0, 1]):
            report = solve(table=table, forward_fraction=band, tolerance=dict(zip(KEYS, SHIFT.tolist())),
                           fraction_tolerance=1e-12)
            for k in KEYS:
                result = report["results"][k]
                bounds = result["interval"]
                fresh = interval(matrix=true[k], squared_norm=2, forward_fraction=band)
                values = [fresh[end]["achieved"] for end in ("minimum", "maximum")]
                result.update(reference=values, covered=bool(bounds and bounds[0] <= min(values)
                                                             and max(values) <= bounds[1]))
            yield dict(report, probes=diagnostics, bias=label, scale=scale)


if __name__ == "__main__":
    for radius, wave in ((142.08, 532), (161, 488)):
        for row in trial(radius, wave):
            print(json.dumps(row, allow_nan=False), flush=True)
