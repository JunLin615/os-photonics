"""Phase-aligned and blind detector extrapolation. #7 8235861220."""
import json
import numpy as np
from os_photonics.cell_recovery import spatial_error, weights
from os_photonics.cooling_cells import deposit
from os_photonics.cooling_points import track
from os_photonics.utilities import guide


def study():
    case = guide("cooling_points")["example"]
    case.pop("source")
    case["receivers_m"].append([[.21e-6, .64e-6], [.36e-6, .84e-6], [.28e-6, .69e-6]])
    case["offsets_s"].append(1e-9)
    case.update(gates=case["gates"][1:], activation_s=4e-9)
    sources = dict(points_m=case.pop("points_m"), power_W=case.pop("power_W"))
    for tau in (.5e-9, 5e-9, 50e-9, 1.7e-9):
        point = track(**case, **sources, tau_s=tau, initial_K=[0.]*3)
        for cells in (8,16,32,64):
            results = {}
            for r in (1,2,3,6,11):
                boxes = deposit(**sources, length_m=case["length_m"], cells=cells*r, method="linear")
                results[r] = track(**case, tau_s=tau, initial_K=[0.]*3,
                                   **{k:boxes[k] for k in ("points_m","power_W","widths_m")})
            for factors in ((1,6), (1,6,11), (1,2), (1,2,3)):
                coeff = list(map(float, weights(factors)))
                y = sum(w*results[r]["rise_K"] for r,w in zip(factors,coeff))
                e = sum(abs(w)*(results[r]["tail_K"]+1e-18) for r,w in zip(factors,coeff))
                tail = point["tail_K"]+1e-18+e
                delta = abs(y-point["rise_K"])
                bound = None
                if factors[1] == 6:
                    bound = spatial_error(**case, cells=cells, factors=factors, tau_s=tau,
                                          power_W=sources["power_W"],
                                          fractions=[[".3",".5",".4"],[".7",".5",".6"]])+tail
                    assert (delta <= bound).all()
                yield dict(tau_s=tau, cells=cells, factors=factors, difference_K=delta.tolist(),
                           pad_K=tail.tolist(), within=int((delta+tail <= 1e-12).sum()),
                           bounded=None if bound is None else int((bound <= 1e-12).sum()),
                           limit_K=None if bound is None else bound.tolist())


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
