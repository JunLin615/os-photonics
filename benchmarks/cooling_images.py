"""Green images and nested quadrature against modal memory. #7 8235788174."""
import json
import numpy as np
from os_photonics.cooling_images import probabilities
from os_photonics.cooling_points import track
from os_photonics.utilities import guide


def temperatures(case, n, periods, start, duration):
    nodes, weights = np.polynomial.legendre.leggauss(n)
    u, w = (nodes+1)/2, weights/2
    times = start+duration*u
    capacity = case["capacity_J_m3K"]
    rows = []
    for box, lag in zip(case["receivers_m"], case["offsets_s"]):
        energy = np.zeros(n)
        for a, b, g in case["history"]:
            age = times[:, None]+lag+a+(b-a)*u
            for x, power in zip(case["points_m"], case["power_W"]):
                mass = probabilities(point_m=x, receiver_m=box, length_m=case["length_m"],
                                     diffusivity_m2_s=case["conductivity_W_mK"]/capacity,
                                     ages_s=age, periods=periods)
                energy += power*g*(b-a)*(mass@w)
        rows.append(energy/(capacity*np.prod(np.diff(box))))
    return u, w, np.array(rows)


def study():
    case = guide("cooling_points")["example"]
    case.pop("source")
    case["receivers_m"].append([[.21e-6, .64e-6], [.36e-6, .84e-6], [.28e-6, .69e-6]])
    case["offsets_s"].append(1e-9)
    case["gates"] = case["gates"][1:]
    start = 4e-9
    modal = {t:track(**case, activation_s=start, initial_K=[0.]*3, tau_s=t)
             for t in (.5e-9, 5e-9, 50e-9, 1.7e-9)}
    for n in (8, 24, 64):
        for periods in (1, 3):
            for j, (a, b) in enumerate(case["gates"]):
                d = a-start+b
                u, w, values = temperatures(case, n, periods, start, d)
                for t, state in modal.items():
                    images = values@(w*(d/t)*np.exp((u-1)*(d/t)))
                    error = abs(images-state["rise_K"][j])+state["tail_K"][j]+1e-18
                    yield dict(nodes=n, periods=periods, tau_s=t, gate=[a,b],
                               images_K=images.tolist(), modal_K=state["rise_K"][j].tolist(),
                               error_K=error.tolist(), within=int((error <= 1e-12).sum()))


if __name__ == "__main__":
    for record in study():
        print(json.dumps(record, allow_nan=False))
