"""Numerical temperature origin comparison, #7 comment 8229865440."""
from functools import partial
import json
import numpy as np
from heat_margin import audit, trial, BOX, HELD, project, physics, BATH
from os_photonics.thermal_residual import budget


def replay(grid, out, truth, use, basis, actual):
    n = grid["shape"][0]
    h = grid["spacing_m"][0]
    fv = project(**dict(BOX, modes=HELD), points_m=out["grid"]["centers_m"],
                 power_W=out["power_W"], shape=[n]*3)
    eigen = fv["eigenvalue_m2_inv"][use]*h**2
    baseline = physics(dict(kind="thermal", grid=dict(grid, generation_W_m3=[0.]*(n**3))))
    rows = {}
    for name, bath in (("original", BATH), ("difference", BATH), ("one", 1.), ("zero", 0.)):
        shifted = dict(grid, faces={"z-": dict(temperature_K=bath)})
        try:
            state = out if bath == BATH else physics(dict(kind="thermal", grid=shifted))
        except ValueError as exc:
            if bath != 0:
                raise
            rows[name] = dict(rejected=str(exc))
            continue
        ref = baseline["temperature_K"] if name == "difference" else bath
        rise = np.asarray(state["temperature_K"])-ref
        reported = actual if name == "original" else rise@basis/len(rise)
        terms = budget(n=n, conductance_W_K=grid["k_W_mK"]*h, power_W=state["power_W"],
                       rise_K=rise, basis=basis, eigenvalue=eigen, reported_K=reported)
        rows[name] = dict(values_K=reported.tolist(), error=max(abs(reported/truth-1)), terms=terms)
    return rows


if __name__ == "__main__":
    for pair in ((-1, 0, 1), (-2, 1, 2)):
        for weights in ((1, .25j, .7), (.5-.5j, 1+.3j, .6)):
            for row in trial(pair, weights, partial(audit, replay=replay)):
                if row:
                    print(json.dumps(row, allow_nan=False), flush=True)
