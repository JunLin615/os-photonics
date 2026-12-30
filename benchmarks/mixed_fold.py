"""Odd bath extension and incorrect even control. #7 8235921863."""
import json
import numpy as np
from os_photonics.cooling_cells import folded
from os_photonics.cell_recovery import spatial_error
from os_photonics.cooling_points import track
from os_photonics.utilities import guide


def study():
    case = guide("cooling_points")["example"]
    case.pop("source")
    case.pop("points_m")
    watts = case.pop("power_W")
    case["receivers_m"].append([[.21e-6,.64e-6],[.36e-6,.84e-6],[.28e-6,.69e-6]])
    case["offsets_s"].append(1e-9)
    case.update(gates=case["gates"][1:], activation_s=4e-9)
    for group, fractions in enumerate(([[".001",".999",".003"],[".993",".007",".997"]],
                                       [[".25",".5","0"],[".5",".75","1"]])):
        points = np.array(fractions,float)*case["length_m"]
        for tau in (.5e-9, 5e-9, 50e-9, 1.7e-9):
            def observe(**src):
                return track(**case, **src, tau_s=tau, initial_K=[0.]*3)

            target = observe(points_m=points, power_W=watts)
            for odd in (False, True):
                previous = None
                for n in (8,16,32,64,128):
                    row = folded(points_m=points, power_W=watts, length_m=case["length_m"],
                                 cells=n, odd_bath=odd)
                    powers = row["equivalent"]["power_W"]
                    assert min(powers) >= 0
                    assert abs(sum(row["cancelled_W"])+powers.sum()-row["input_W"]) < 1e-26
                    fine = observe(**row["equivalent"])
                    coarse, previous = previous, fine
                    if not coarse:
                        continue
                    delta = abs((4*fine["rise_K"]-coarse["rise_K"])/3-target["rise_K"])
                    pad = (4*fine["tail_K"]+coarse["tail_K"])/3+target["tail_K"]+8e-18/3
                    bound = None
                    if odd:
                        bound = spatial_error(**case, fractions=fractions, power_W=watts, cells=n//2,
                                              factors=(1,2), method="folded", tau_s=tau)+pad
                        assert (delta <= bound).all()
                    yield dict(held=group, method="odd" if odd else "even", cells=n//2, tau_s=tau,
                               difference_K=delta.tolist(), pad_K=pad.tolist(),
                               fine_cancelled_W=row["cancelled_W"], fine_equivalent_W=powers.sum(),
                               within=int((delta+pad <= 1e-12).sum()),
                               bounded=None if bound is None else int((bound <= 1e-12).sum()))


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
