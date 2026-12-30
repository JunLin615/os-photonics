"""Unaligned positive cubic deposition and two-grid extrapolation. #7 8235893688."""
import json
from fractions import Fraction as F
import numpy as np
from os_photonics.cell_recovery import spatial_error
from os_photonics.cooling_cells import deposit
from os_photonics.cooling_points import track
from os_photonics.utilities import guide


def study():
    case = guide("cooling_points")["example"]
    case.pop("source")
    case.pop("points_m")
    case["receivers_m"].append([[.21e-6, .64e-6], [.36e-6, .84e-6], [.28e-6, .69e-6]])
    case["offsets_s"].append(1e-9)
    case.update(gates=case["gates"][1:], activation_s=4e-9)
    length, power = case["length_m"], case.pop("power_W")
    for held, fractions in enumerate(([[".3",".5",".4"],[".7",".5",".6"]],
                                      [[".327",".453",".389"],[".691",".582",".614"]])):
        points = np.array([[float(F(v)*F("1e-6")) for v in row] for row in fractions])
        for tau in (.5e-9, 5e-9, 50e-9, 1.7e-9):
            def evaluate(**sources):
                return track(**case, **sources, tau_s=tau, initial_K=[0.]*3)

            point = evaluate(points_m=points, power_W=power)
            for method in ("linear", "cubic"):
                previous = None
                for count in (8,16,32,64,128):
                    boxes = deposit(points_m=points, power_W=power, length_m=length,
                                    cells=count, method=method)
                    assert np.linalg.norm(boxes.pop("centroid_shift_m")) < 1e-20
                    assert abs(boxes.pop("power_error_W")) < 1e-26
                    fine = evaluate(**boxes)
                    coarse, previous = previous, fine
                    if not coarse:
                        continue
                    y = (4*fine["rise_K"]-coarse["rise_K"])/3
                    pad = (4*fine["tail_K"]+coarse["tail_K"])/3+point["tail_K"]+8e-18/3
                    delta = abs(y-point["rise_K"])
                    bound = None
                    if method == "cubic":
                        bound = spatial_error(**case, method=method, cells=count//2, factors=(1,2),
                                              tau_s=tau, fractions=fractions, power_W=power)+pad
                        assert (delta <= bound).all()
                    yield dict(held=held, tau_s=tau, method=method, cells=count//2,
                               difference_K=delta.tolist(), pad_K=pad.tolist(),
                               within=int((delta+pad <= 1e-12).sum()),
                               bounded=None if bound is None else int((bound <= 1e-12).sum()),
                               limit_K=None if bound is None else bound.tolist())


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
