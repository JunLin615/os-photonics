"""Matched finest resolution with two positive source rules. #7 8238392377."""
import json
from fractions import Fraction as F
import numpy as np
from os_photonics.cell_recovery import spatial_error, weights
from os_photonics.cooling_cells import deposit
from os_photonics.cooling_points import track
from os_photonics.utilities import guide


def study(plans=None):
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
            default = [(method, n//max(f), f) for method,f in
                       (("cubic",(1,2)), ("gaussian5",(1,2,4))) for n in (64,128,256)]
            data = {}
            for method, base, factors in default if plans is None else plans:
                coeff = [float(w) for w in weights(factors,even=True)]
                for factor in factors:
                    count = base*factor
                    if (method,count) in data:
                        continue
                    boxes = deposit(points_m=points,power_W=power,length_m=length,
                                    cells=count,method=method)
                    assert np.linalg.norm(boxes.pop("centroid_shift_m")) < 1e-20
                    assert abs(boxes.pop("power_error_W")) < 1e-26
                    data[method,count] = evaluate(**boxes)
                runs = [data[method,base*r] for r in factors]
                y = sum(w*r["rise_K"] for w,r in zip(coeff,runs))
                pad = sum(abs(w)*(r["tail_K"]+1e-18) for w,r in zip(coeff,runs))
                pad += point["tail_K"]+1e-18
                delta = abs(y-point["rise_K"])
                limit = spatial_error(**case,method=method,cells=base,factors=factors,
                                      tau_s=tau,fractions=fractions,power_W=power)+pad
                assert (delta<=limit).all()
                yield dict(held=held,tau_s=tau,method=method,finest=base*max(factors),
                           within=int((delta+pad<=1e-12).sum()),
                           bounded=int((limit<=1e-12).sum()),difference_K=delta.tolist(),
                           pad_K=pad.tolist(),limit_K=limit.tolist())


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row,allow_nan=False),flush=True)
