"""Continuous reset uncertainty with ungrouped replay. #7 8234488234."""
from itertools import product
import json
import numpy as np
from os_photonics.cooling_clock import prepare
from os_photonics.cooling_points import observe
from os_photonics.reset_band import enclose
from os_photonics.utilities import guide


def study():
    case = guide("cooling_points")["example"]
    case.pop("source")
    geometry = case.copy()
    protocol = {key: geometry.pop(key) for key in ("history", "gates", "offsets_s")}
    table = prepare(**geometry)
    for tau, radius in product((.5e-9, 5e-9, 50e-9, 1.7e-9), (.01, 1e-4, 1e-6)):
        limits = tau*np.array([1-radius, 1+radius])
        refs = [observe(**dict(case, order=40, reset_tau_s=t)) for t in np.linspace(*limits, 5)]
        values = np.array([r["rise_K"] for r in refs])
        err = np.array([r["tail_K"] for r in refs])+1e-18
        gap = (values-err).max(0)-(values+err).min(0)
        for panels in (1, 16):
            band = enclose(prepared=table, **protocol, tau_s=limits, panels=panels, padding_K=1e-18)
            a, b = band["lower_K"], band["upper_K"]
            excess = np.maximum(a-values-err, values-err-b).max(0)
            within, separated = b-a <= 2e-12, gap > 2e-12
            assert not np.any(within & separated)
            yield dict(tau_s=tau, radius=radius, panels=panels, within=int(within.sum()),
                       separated=int(separated.sum()), consistent=int((excess <= 0).sum()),
                       excess_K=excess.tolist(), gap_K=gap.tolist(),
                       **{k: v.tolist() for k, v in band.items()})


if __name__ == "__main__":
    for r in study():
        print(json.dumps(r, allow_nan=False))
