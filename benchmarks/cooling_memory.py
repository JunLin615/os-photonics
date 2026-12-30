"""Continuous readout against raw thermal samples. #7 8235401681."""
import json
import numpy as np
from os_photonics.cooling_points import observe, track
from os_photonics.utilities import guide


def study():
    case = guide("cooling_points")["example"]
    case.pop("source")
    windows = np.array(case.pop("gates"))
    start = 4e-9
    durations = windows[:, 0]-start+windows[:, 1]
    for n in (24, 64):
        nodes, weights = np.polynomial.legendre.leggauss(n)
        ages = durations[:, None]*(1-nodes)/2
        times = start+durations[:, None]*(1+nodes)/2
        raw = observe(**dict(case, order=40), gates=np.column_stack(
            (times.ravel(), np.zeros(times.size))))
        for tau in (.5e-9, 5e-9, 50e-9, 1.7e-9):
            kernel = weights*durations[:, None]/(2*tau)*np.exp(-ages/tau)

            def integrate(field):
                return np.einsum("ij,ijk->ik", kernel, raw[field].reshape(len(windows), n, -1))

            state = track(**case, gates=windows, activation_s=start, initial_K=[0, 0], tau_s=tau)
            reset = observe(**case, gates=windows, reset_tau_s=tau)
            mass = -np.expm1(-windows[:, 1:]/tau)
            err = abs(integrate("rise_K")-state["rise_K"])+integrate("tail_K")+state["tail_K"]+1e-18
            diff = abs(state["rise_K"]-mass*reset["rise_K"])
            pad = state["tail_K"]+mass*reset["tail_K"]+1e-18
            yield dict(nodes=n, tau_s=tau, rise_K=state["rise_K"].tolist(),
                       check_K=err.tolist(), within=int((err <= 1e-12).sum()),
                       reset_difference_K=diff.tolist(),
                       reset_within=int(((diff+pad)[1:] <= 1e-12).sum()),
                       reset_separated=int(((diff-pad)[1:] > 1e-12).sum()))


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
