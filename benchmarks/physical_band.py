"""Revisit only unresolved boxes from memory_band JSONL. #7 8235472215."""
from itertools import product
import json
import sys
import numpy as np
from os_photonics.cooling_clock import prepare
from os_photonics.cooling_points import track
from os_photonics.memory_band import enclose
from os_photonics.utilities import guide


def refine(rows):
    case = guide("cooling_points")["example"]
    case.pop("source")
    protocol = {k: np.array(case.pop(k)) for k in ("history", "gates", "offsets_s")}
    protocol["gates"] = protocol["gates"][1:]
    prepared = prepare(**case)
    for row in rows:
        if row["panels"] != 16:
            continue
        low, high, gap = [np.array(row[k]) for k in ("lower_K", "upper_K", "gap_K")]
        pending = (high-low > 2e-12) & (gap <= 2e-12)
        if not pending.any():
            continue
        m, f, t, r = (row[k] for k in ("material", "timing", "tau_s", "lifetime"))
        values = []
        mat = 1-m, 1+m
        for k, c, scale, tau in [*product(mat, mat, (1-f, 1+f), (t*(1-r), t*(1+r))),
                                 (1., 1., 1., t)]:
            values.append(track(**dict(case, order=40,
                                       conductivity_W_mK=k*case["conductivity_W_mK"],
                                       capacity_J_m3K=c*case["capacity_J_m3K"]),
                                history=protocol["history"]*[scale, scale, 1.],
                                gates=protocol["gates"]*scale, offsets_s=protocol["offsets_s"]*scale,
                                activation_s=4e-9*scale, initial_K=[0., 0.], tau_s=tau))
        for n in (16, 128):
            bound = enclose(prepared=prepared, **protocol, activation_s=4e-9, initial_K=[0., 0.],
                            conductivity=(1-m, 1+m), capacity=(1-m, 1+m), clock=(1-f, 1+f),
                            tau_s=(t*(1-r), t*(1+r)), panels=n, padding_K=1e-18, physical=True)
            width = np.minimum(high, bound["upper_K"])-np.maximum(low, bound["lower_K"])
            for value in values:
                y, e = value["rise_K"], value["tail_K"]+1e-18
                assert (bound["lower_K"] <= y+e).all() and (bound["upper_K"] >= y-e).all()
            assert (width >= gap).all() and np.all(width >= 0)
            yield dict(tau_s=t, lifetime=r, timing=f, material=m, panels=n,
                       pending=pending.tolist(), width_K=width.tolist(), gap_K=gap.tolist(),
                       resolved=int((pending & (width <= 2e-12)).sum()),
                       **{k: v.tolist() for k, v in bound.items()})


if __name__ == "__main__":
    for record in refine(map(json.loads, sys.stdin)):
        print(json.dumps(record, allow_nan=False))
