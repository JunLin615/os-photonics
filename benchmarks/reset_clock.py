"""Independent absolute detector lifetime and a common time scale. #7 8235166449."""
from itertools import product
import json
import numpy as np
from os_photonics.cooling_clock import prepare
from os_photonics.cooling_points import observe
from os_photonics.reset_band import clock_band
from os_photonics.utilities import guide


def study():
    geometry = guide("cooling_points")["example"]
    geometry.pop("source")
    protocol = {k: np.array(geometry.pop(k)) for k in ("history", "gates", "offsets_s")}
    model = prepare(**geometry)
    for tau, r, s in product((.5e-9, 5e-9, 50e-9, 1.7e-9), (.01, .0001), (.0001, .000001)):
        clock = 1-s, 1+s
        limits = tau*(1-r), tau*(1+r)
        values, errors = [], []
        for factor, lifetime in product(np.linspace(*clock, 5), np.linspace(*limits, 5)):
            v = observe(**dict(geometry, order=40), gates=protocol["gates"]*factor,
                        offsets_s=protocol["offsets_s"]*factor, reset_tau_s=lifetime,
                        history=protocol["history"]*[factor, factor, 1.])
            values.append(v["rise_K"])
            errors.append(v["tail_K"]+1e-18)
        y, e = np.array(values), np.array(errors)
        gap = (y-e).max(0)-(y+e).min(0)
        edges = [0, 4, 20, 24]
        missed = (np.maximum((y-e).max(0)-(y+e)[edges].max(0),
                             (y-e)[edges].min(0)-(y+e).min(0)) > 0)
        for panels in (1, 16):
            b = clock_band(prepared=model, **protocol, tau_s=limits, clock=clock,
                           panels=panels, clock_panels=panels, padding_K=1e-18)
            lo, hi = b["lower_K"], b["upper_K"]
            excess = np.maximum(lo-y-e, y-e-hi).max(0)
            within, separated = hi-lo <= 2e-12, gap > 2e-12
            assert not (within & separated).any()
            yield dict(tau_s=tau, tau_radius=r, clock_radius=s, panels=panels,
                       within=int(within.sum()), separated=int(separated.sum()),
                       corner_misses=int(missed.sum()), consistent=int((excess <= 0).sum()),
                       excess_K=excess.tolist(), gap_K=gap.tolist(),
                       **{k: v.tolist() for k, v in b.items()})


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
