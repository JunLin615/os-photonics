"""Joint material, time and detector box test. #7 8235430505."""
from itertools import product
import json
import numpy as np
from os_photonics.cooling_clock import prepare
from os_photonics.cooling_points import track
from os_photonics.memory_band import enclose
from os_photonics.utilities import guide


def study():
    case = guide("cooling_points")["example"]
    case.pop("source")
    protocol = {k: np.array(case.pop(k)) for k in ("history", "gates", "offsets_s")}
    protocol["gates"] = protocol["gates"][1:]
    prepared = prepare(**case)
    start, initial = 4e-9, [0., 0.]
    for tau, material, timing, lifetime in product((.5e-9, 5e-9, 50e-9, 1.7e-9),
                                                   (1e-6, 1e-4), (1e-6, 1e-4), (1e-4, .01)):
        mat, clock = (1-material, 1+material), (1-timing, 1+timing)
        limits = tau*(1-lifetime), tau*(1+lifetime)
        raw = []
        for k, c, f, t in [*product(mat, mat, clock, limits), (1., 1., 1., tau)]:
            raw.append(track(**dict(case, conductivity_W_mK=k*case["conductivity_W_mK"],
                                    capacity_J_m3K=c*case["capacity_J_m3K"], order=40),
                             activation_s=f*start, initial_K=initial, tau_s=t,
                             history=protocol["history"]*[f, f, 1.], gates=protocol["gates"]*f,
                             offsets_s=protocol["offsets_s"]*f))
        y, e = [np.array([r[key] for r in raw]) for key in ("rise_K", "tail_K")]
        e += 1e-18
        gap = (y-e).max(0)-(y+e).min(0)
        for panels in (1, 16):
            box = enclose(prepared=prepared, **protocol, activation_s=start, initial_K=initial,
                          conductivity=mat, capacity=mat, clock=clock, tau_s=limits,
                          panels=panels, padding_K=1e-18)
            lo, hi = box["lower_K"], box["upper_K"]
            excess = np.maximum(lo-y-e, y-e-hi).max(0)
            within, separated = hi-lo <= 2e-12, gap > 2e-12
            assert not (within & separated).any()
            yield dict(tau_s=tau, material=material, timing=timing, lifetime=lifetime,
                       panels=panels, within=int(within.sum()), separated=int(separated.sum()),
                       consistent=int((excess <= 0).sum()), excess_K=excess.tolist(),
                       gap_K=gap.tolist(), **{k: v.tolist() for k, v in box.items()})


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
