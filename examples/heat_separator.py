"""Fixed-table exclusion checks for #7 registration 8229625162."""
import json
import numpy as np
from heat_set import trial, BOX
from os_photonics.thermal_modes import _matrix
from os_photonics.source_separator import separate


def audit(pair, weights, axis, n, source, centers, deposited, obs, bands, limit, valid):
    p = np.asarray(deposited)
    active = p > 0
    total = np.sum(source["power_W"], dtype=float)
    target = _matrix(source["points_m"], source["power_W"], BOX)@(np.asarray(source["power_W"])/total)
    training = _matrix(centers, deposited, BOX)[1:, active]
    # Preserve exact unit mass separately. Round training bands outwards.
    bounds = np.nextafter(target[1:, None]+np.array([-1e-9, 1e-9]), [-np.inf, np.inf])
    args = {} if limit is None else dict(base=p[active]/total, limit=np.nextafter(limit+1e-9, np.inf))
    table = dict(matrix=np.vstack([training, obs[:, active]]).tolist(),
                 bands=np.vstack([bounds, bands]).tolist(), training_rows=len(training),
                 active_indices=np.flatnonzero(active).tolist())
    if args:
        table.update(base=args["base"].tolist(), limit=args["limit"])
    return dict(table=table, pair=pair, weights=[[c.real, c.imag] for c in weights], axis=axis, n=n,
                limit=limit, training=separate(matrix=training, bands=bounds, **args),
                joint=separate(matrix=np.vstack([training, obs[:, active]]),
                               bands=np.vstack([bounds, bands]), **args))


if __name__ == "__main__":
    for pair in ((-1, 0, 1), (-2, 1, 2)):
        for weights in ((1, .25j, .7), (.5-.5j, 1+.3j, .6)):
            for row in trial(pair, weights, audit):
                print(json.dumps(row, allow_nan=False), flush=True)
