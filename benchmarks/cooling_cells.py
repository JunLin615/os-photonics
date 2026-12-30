"""Uniform volume deposition under continuous detector tracking. #7 8235825257."""
import json
import numpy as np
from os_photonics.cooling_cells import deposit
from os_photonics.cooling_points import track
from os_photonics.utilities import guide


def study():
    case = guide("cooling_points")["example"]
    case.pop("source")
    case["receivers_m"].append([[.21e-6, .64e-6], [.36e-6, .84e-6], [.28e-6, .69e-6]])
    case["offsets_s"].append(1e-9)
    case.update(gates=case["gates"][1:], activation_s=4e-9, initial_K=[0.]*3)
    for tau in (.5e-9, 5e-9, 50e-9, 1.7e-9):
        point = track(**case, tau_s=tau)
        for cells in (8, 16, 32, 64, 128, 256):
            for method in ("nearest", "linear"):
                boxes = deposit(**{k:case[k] for k in ("points_m", "power_W", "length_m")},
                                cells=cells, method=method)
                shift = boxes.pop("centroid_shift_m")
                residual = boxes.pop("power_error_W")
                assert abs(residual) < 1e-26
                if method == "linear":
                    assert np.linalg.norm(shift) < 1e-20
                state = track(**dict(case, **boxes), tau_s=tau)
                delta = state["rise_K"]-point["rise_K"]
                pad = state["tail_K"]+point["tail_K"]+2e-18
                checks = {}
                if cells == 8:
                    for n in (4, 8):
                        t, w = np.polynomial.legendre.leggauss(n)
                        u = np.array(np.meshgrid(t,t,t)).reshape(3,-1).T/2
                        weights = np.prod(np.array(np.meshgrid(w,w,w)).reshape(3,-1),axis=0)/8
                        samples = boxes["points_m"][:,None,:]+boxes["widths_m"][:,None,:]*u
                        powers = boxes["power_W"][:,None]*weights
                        raw = track(**dict(case, points_m=samples.reshape(-1,3),
                                           power_W=powers.ravel()), tau_s=tau)
                        checks[n] = abs(raw["rise_K"]-state["rise_K"]).tolist()
                yield dict(tau_s=tau, method=method, cells=cells, shift_m=shift.tolist(),
                           power_error_W=residual, difference_K=delta.tolist(), pad_K=pad.tolist(),
                           within=int((abs(delta)+pad <= 1e-12).sum()),
                           separated=int((abs(delta)-pad > 1e-12).sum()), gauss_K=checks)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
