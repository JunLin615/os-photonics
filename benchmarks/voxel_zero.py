"""Voxel estimates at fixed centers of certified force brackets. #1110 comment 8232530030."""
from itertools import product
import json
import sys

import numpy as np
from flint import arb, ctx
from os_photonics.graded_increment import compare, KEYS
from os_photonics.radial_forecast import predict
from os_photonics.utilities import guide


def trial(record):
    r, d = float(record["radius_nm"]), float(record["center"])
    target = [arb(0), arb(record["torque_Nm"]["truth"]), arb(record["net_W"]["truth"]), arb(0)]
    ref = [float(t.mid()) for t in target]
    omega = 2*np.pi*299792458e9/532
    radial = predict(radius_nm=r, wavelength_nm=532, mean_index=[1.5, .01], spin=1, counter=[0, 1],
                     irradiance_W_m2=1000, angles_deg=[90], nodes=5, gradients=[d])
    power = np.array([v["values"][2] for v in radial["rows"][0]["levels"]])
    base = guide("graded_increment")["example"]

    def score(pair, shifts):
        delta = np.maximum(abs(pair[1]-pair[0]), shifts)
        force = abs(arb(float(pair[1, 0])))
        errors, passed = [], []
        for i in (1, 2, 3):
            key = KEYS[i]
            y = arb(float(pair[1, i]))
            t = target[i]
            err = y-t
            floor = arb(str(base["resolution"][key]))
            ok = (arb(float(delta[i])) <= floor and 2*t.rad() <= floor and
                  abs(err) <= arb(str(base["caps"][key])))
            if i != 3:
                ok = ok and y*t > 0 and abs(t) > floor and abs(y) > floor and 20*abs(err) <= abs(t)
            passed.append(ok)
            errors.append(str(err))
        return dict(values=pair.tolist(), shift=delta.tolist(), error=errors, passed=passed,
                    joint=all(passed), above_floor=force > arb("1e-28"), above_cap=force > arb("3e-22"))

    for n, (axis, x) in product((6, 7, 8), (([0, 0, 1], [1, 0, 0]), ([1, 1, 1], [1, -1, 0]))):
        q = dict(base, radius_nm=r, wavelength_nm=532, diameter_cells=n, gradients=[d],
                 targets=[[ref, ref]], axis=axis, transverse=x)
        result = compare(**q)
        row, = result["rows"]
        scores = {}
        for key in ("direct", "increment"):
            y = np.array(row[key]["values"])
            scores[key] = score(y, row[key]["shift"])
            adjusted = y.copy()
            adjusted[:, 1] += (power-y[:, 2])/omega
            adjusted[:, 2] = power
            scores[key+"_radial"] = score(adjusted, row[key]["shift"])
        yield dict(radius_nm=r, center=d, cells=n, axis=axis, transverse=x, scores=scores,
                   target=list(map(str, target)), radial_W=power.tolist())


if __name__ == "__main__":
    with ctx.workprec(256):
        for line in sys.stdin:
            row = json.loads(line)
            if row["method"] == "shared" and row["nodes"] == 5:
                for out in trial(row):
                    print(json.dumps(out, allow_nan=False), flush=True)
