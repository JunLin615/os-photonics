"""Dual lower-power repeats for an affine bias. #1110 comment 8234922998."""
from itertools import product
import json
from jones_probe import setup
import numpy as np
from os_photonics.jones_probe import recover, timed, pilot, segmented
from os_photonics.jones_split import interval
from os_photonics.jones_table import KEYS, export, solve
from voxel_jones import SHIFT


def trial(r, w, data_set, scale, ratio, control, pilots=False, shared=False, segments=None, shutter=None):
    true, inputs, responses, exact = data_set
    fitted, bounds, checks = {}, {}, {}
    t = np.arange(18)
    offsets = 32+4*t+np.tile([.8, -.8], 9)
    if control in ("curved", "bounded"):
        offsets += t*t
    for k, tol in zip(KEYS, SHIFT):
        error = scale*tol
        ideal = np.array([v[k] for v in exact])
        data = dict(squared_norm=2, readings=ideal+error*offsets[1:-1], errors=[error]*16)
        anchors = [[i, ratio*ideal[0]+error*offsets[i], error] for i in (0, 17)]
        if segments is not None:
            for j in range(1, segments):
                time = 17*j/segments
                shift = 32+4*time+time**2+(.8 if j % 2 else -.8)
                anchors.insert(j, [time, ratio*ideal[0]+error*shift, error])
            if shutter is not None:
                data, anchors = shutter(ideal, ratio, anchors, error)
            result = segmented(**data, times_s=t[1:-1].tolist(), power_ratio=ratio,
                               anchors=anchors, curvature=2*error)
        elif control == "single":
            result = recover(**data, repeat=[ratio, *anchors[0][1:]])
        else:
            result = timed(**data, times_s=t[1:-1].tolist(), power_ratio=ratio, anchors=anchors,
                           curvature=2*error if control == "bounded" else 0, shared=shared)
        fitted[k], bounds[k] = result["matrix"], result["operator_error"]
        diff = np.linalg.norm(fitted[k]-true[k], ord=2)
        held = [bool(abs(np.vdot(v, fitted[k]@v).real-ref[k]) <= 2*bounds[k]+tol)
                for v, ref in zip(inputs, responses)]
        checks[k] = dict(anchors=anchors, readings=data["readings"].tolist(), error=error,
                         matrix=bool(diff <= bounds[k]), difference=diff, held=held)
        if shutter is not None:
            checks[k]["anchors"] = [[t, value, str(e)] for t, value, e in anchors]
            checks[k]["errors"] = list(map(str, data["errors"]))
        if shared:
            checks[k]["separate_error"] = result["separate_error"]
        if pilots:
            probes = []
            for time in (8.5, .5):
                shift = 32+4*time+.8+(time**2 if control == "bounded" else 0)
                reading = [time, ratio*ideal[0]+shift*error, error]
                probes.append(dict(reading=reading, **pilot(anchors=anchors, reading=reading)))
            checks[k]["pilots"] = probes
    out = export(forms=fitted, radius_nm=r, wavelength_nm=w,
                 irradiance_W_m2=1000, squared_norm=2, operator_error=bounds,
                 source="timed synthetic probes", budget_source="hard anchor and probe errors")
    for band in ([.5, .5], [.49, .51], [0, 1]):
        report = solve(table=out, forward_fraction=band, tolerance=dict(zip(KEYS, SHIFT.tolist())),
                       fraction_tolerance=1e-12)
        for k in KEYS:
            result = report["results"][k]
            limits = result["interval"]
            reference = interval(matrix=true[k], squared_norm=2, forward_fraction=band)
            result["covered"] = bool(limits and limits[0] <= reference["minimum"]["achieved"]
                                    and limits[1] >= reference["maximum"]["achieved"])
        yield dict(report, checks=checks, control=control, scale=scale, ratio=ratio)


if __name__ == "__main__":
    for r, w in ((142.08, 532), (161, 488)):
        data_set = setup(r, w)
        for args in product((1, 10), (.25, .5, .875), ("affine", "single", "curved")):
            for result in trial(r, w, data_set, *args):
                print(json.dumps(result, allow_nan=False))
