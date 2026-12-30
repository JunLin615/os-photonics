"""Reset detector integrals against sampled transients. #7 8234456000."""
import json
import numpy as np
from os_photonics.cooling_points import observe
from os_photonics.utilities import guide


def study():
    case = guide("cooling_points")["example"]
    case.pop("source")
    base = observe(**case)
    for tau in (.5e-9, 5e-9, 50e-9, 1.7e-9):
        actual = observe(**case, reset_tau_s=tau)
        change = abs(actual["rise_K"]-base["rise_K"])+base["tail_K"]+actual["tail_K"]+1e-18
        for n in (8, 24):
            nodes, weights = np.polynomial.legendre.leggauss(n)
            gap = []
            for i, (start, width) in enumerate(case["gates"]):
                elapsed = width*(nodes+1)/2
                gates = [[start+s, 0.] for s in elapsed]
                fine = observe(**dict(case, gates=gates, order=40))
                z = width/tau
                kernel = weights/2
                if z:
                    kernel *= np.exp((elapsed-width)/tau)*z/(-np.expm1(-z))
                delta = abs(kernel@fine["rise_K"]-actual["rise_K"][i])
                gap.append(delta-kernel@fine["tail_K"]-actual["tail_K"][i]-1e-18)
            excess = np.array(gap)
            yield dict(tau_s=tau, nodes=n, excess_K=excess.tolist(),
                       agree=int((excess <= 0).sum()), uniform_error_K=change.tolist(),
                       within=int((change <= 1e-12).sum()))


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
