"""Continuous detector state, bounded gain and arbitrary fixed dark. #7 8237968465."""
from itertools import product
import json
import numpy as np
from os_photonics.cooling_clock import prepare
from os_photonics.cooling_points import track
from os_photonics.memory_band import enclose
from os_photonics.memory_fit import compatible
from os_photonics.utilities import guide


def study():
    case = guide("cooling_points")["example"]
    case.pop("source")
    protocol = {k: case.pop(k) for k in ("history", "gates", "offsets_s")}
    start = 4e-9
    ends = np.array([4,6,9,13,17,24,32,48,72])*1e-9
    protocol.update(gates=np.column_stack((ends, np.zeros_like(ends))), activation_s=start)
    thermal = prepare(**case)
    scenarios = list(product((.5,1.7,5.,50.), (1e-12,1e-9), (3,9)))
    truth = {}
    for ns, _, _ in scenarios:
        if ns not in truth:
            state = track(**dict(case, order=40), **protocol, initial_K=[20e-9,60e-9], tau_s=ns*1e-9)
            truth[ns] = state["rise_K"]*[.91,1.08]+[30e-9,-10e-9]
    survivors = {key: [] for key in scenarios}
    edges = np.geomspace(.25e-9, 100e-9, 257)
    for u,v in zip(edges, edges[1:]):
        box = enclose(prepared=thermal, **protocol, initial_K=[0.,0.], conductivity=[1.,1.],
                      capacity=[1.,1.], clock=[1.,1.], tau_s=(u,v), panels=2, padding_K=1e-18)
        for key in scenarios:
            ns, error, count = key
            ids = [0,4,6] if count == 3 else list(range(9))
            if all(compatible(lower_K=box["lower_K"][ids,i], upper_K=box["upper_K"][ids,i],
                              elapsed_s=ends[ids]-start, tau_s=(u,v), readings_K=truth[ns][ids,i],
                              errors_K=[error]*count, gain=[.8,1.2], initial_K=[0.,1e-7])
                   for i in range(2)):
                survivors[key].append([float(u), float(v)])
    for (ns,error,count), cells in survivors.items():
        t = ns*1e-9
        assert any(u <= t <= v for u,v in cells)
        yield dict(ns=ns, error_K=error, gates=count, cells_s=cells,
                   within=cells[0][0]>=.95*t and cells[-1][1]<=1.05*t)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
