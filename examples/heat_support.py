"""Uniform cell sources versus point transfers. #7 registration 8230479387."""
import json
import numpy as np
from heat_set import (HELD, BOX, MODES, optical, point_heat, deposit, physics, K, L,
                      BATH, project, match)

NEW = [[0, 0, 3], [0, 2, 1], [2, 0, 1], [2, 2, 0], [1, 2, 1], [2, 1, 1]]
GROUPS = dict(train=MODES, old=HELD, new=NEW)
ALL = dict(BOX, modes=MODES+HELD+NEW)


def replay(grid, centers, widths, p):
    n = grid["shape"][0]
    args = dict(ALL, points_m=centers, power_W=p)
    fv = project(**args, shape=grid["shape"])
    values = dict(source=project(**args, widths_m=widths)["projection_K"],
                  center=project(**args)["projection_K"], discrete=fv["projection_K"])
    for key, bath in (("original", BATH), ("shifted", 1.)):
        problem = dict(grid, faces={"z-": dict(temperature_K=bath)},
                       generation_W_m3=(p/(L/n)**3).tolist())
        state = physics(dict(kind="thermal", grid=problem))
        values[key] = (np.asarray(state["temperature_K"])-bath)@fv["basis"]/len(p)
    return values


def trials(pair, weights, evaluate):
    solutions = [optical(pair, weights, i) for i in (0, 1)]
    for axis, frame in (("z", np.eye(3)), ("x", np.eye(3)[[2, 0, 1]])):
        volumes = [point_heat(out, source="synthetic", axes_bench=frame) for out in solutions]
        sources = [dict(points_m=v["points_m"], power_W=v["power_W"]) for v in volumes]
        for n in (4, 8, 12):
            grid = deposit(**sources[1], shape=[n]*3, spacing_m=[L/n]*3, origin_m=BOX["origin_m"])
            grid.update(k_W_mK=K, faces={"z-": dict(temperature_K=BATH)})
            out = physics(dict(kind="thermal", grid=grid))
            centers = np.asarray(out["grid"]["centers_m"])
            for kind, widths in (("point", None), ("uniform", [L/n]*3)):
                fit = match(**sources[1], **BOX, centers_m=centers, deposited_W=out["power_W"],
                            widths_m=widths)
                p = fit.pop("power_W", None)
                row = dict(pair=pair, weights=[[w.real, w.imag] for w in weights], axis=axis,
                           n=n, kind=kind, **fit)
                if p is not None:
                    row.update(nonzero_W=[[int(i), p[i]] for i in np.flatnonzero(p)],
                               **evaluate(grid, centers, widths, p, sources))
                yield row


def audit(grid, centers, widths, p, sources):
    low, ref = [project(**ALL, **s)["projection_K"] for s in sources]
    values = replay(grid, centers, widths, p)
    result = []
    for i, group in enumerate(k for k, modes in GROUPS.items() for _ in modes):
        scale = abs(ref[i])
        valid = bool(scale > 1e-12 and abs(low[i]-ref[i]) <= 1e-4*scale)
        v = {k: a[i] for k, a in values.items()}
        errors = dict(map=v["source"]-ref[i], smear=v["center"]-v["source"],
                      operator=v["discrete"]-v["center"], solve=v["original"]-v["discrete"],
                      offset=v["original"]-v["shifted"])
        result.append(dict(group=group, mode=ALL["modes"][i], reference_K=ref[i],
                           refinement_K=low[i]-ref[i], valid=valid, values_K=v, errors_K=errors,
                           passed={k: bool(valid and abs(a-ref[i]) <= .01*scale)
                                   for k, a in v.items()}))
    return dict(projections=result)


def run(evaluate):
    for pair in ((-1, 0, 1), (-2, 1, 2)):
        for weights in ((1, .25j, .7), (.5-.5j, 1+.3j, .6)):
            for row in trials(pair, weights, evaluate):
                print(json.dumps(row, allow_nan=False), flush=True)


if __name__ == "__main__":
    run(audit)
