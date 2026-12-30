"""Minimax held error and redistribution budget. #7 comment 8229800572."""
import json
import numpy as np
from heat_set import trial, BOX, K, L, BATH, physics, deposit, project, HELD
from os_photonics.thermal_modes import _matrix
from os_photonics.source_margin import bracket


def audit(pair, weights, axis, n, source, centers, deposited, obs, bands, limit, valid, replay=None):
    if limit is not None or n == 4:
        return None
    p = np.asarray(deposited)
    active = p > 0
    total = np.sum(source["power_W"], dtype=float)
    target = _matrix(source["points_m"], source["power_W"], BOX)@(np.asarray(source["power_W"])/total)
    training = _matrix(centers, deposited, BOX)[1:, active]
    truth = project(**dict(BOX, modes=HELD), **source)["projection_K"]
    use = np.flatnonzero(valid)
    np.testing.assert_allclose(truth[use], bands.mean(axis=1), rtol=1e-14, atol=0)
    result = {}
    for name, budget in ([("error", None), ("movement", .01)] if n == 12 else [("error", None)]):
        row = bracket(training=training, target=target[1:], tolerance=1e-9, base=p[active]/total,
                      observations=obs[:, active], reference=truth[use], relative=budget)
        if "raw" in row:
            grid = deposit(**source, shape=[n]*3, spacing_m=[L/n]*3, origin_m=BOX["origin_m"])
            fractions = np.zeros_like(p)
            fractions[active] = row["raw"]
            grid.update(k_W_mK=K, faces={"z-": dict(temperature_K=BATH)},
                        generation_W_m3=(fractions/fractions.sum()*total/(L/n)**3).tolist())
            out = physics(dict(kind="thermal", grid=grid))
            basis = project(**dict(BOX, modes=HELD), points_m=centers, power_W=p)["basis"]
            actual = (np.array(out["temperature_K"])-BATH)@basis[:, use]/len(p)
            if replay is not None:
                row["replay"] = replay(grid, out, truth[use], use, basis[:, use], actual)
            row.update(physics_K=actual.tolist(), physics_error=max(abs(actual/truth[use]-1)))
        result[name] = row
    return dict(pair=pair, weights=[[c.real, c.imag] for c in weights], axis=axis, n=n,
                modes=[HELD[i] for i in use], reference_K=truth[use].tolist(), results=result)


if __name__ == "__main__":
    for pair in ((-1, 0, 1), (-2, 1, 2)):
        for weights in ((1, .25j, .7), (.5-.5j, 1+.3j, .6)):
            for row in trial(pair, weights, audit):
                if row:
                    print(json.dumps(row, allow_nan=False), flush=True)
