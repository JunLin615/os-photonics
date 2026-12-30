"""Period gain error on the fixed thermal Galerkin model."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_period_bound import period_bound


def compare(power, ratio, fraction, gain):
    data = example()
    print("W ratio fraction multiplier", power, ratio, fraction, gain, flush=True)
    for n in (128, 512, 2048):
        rows = []
        for m in (n, 2*n):
            row = period_bound(pump=data["pump"], thermal=data["thermal"], bath_K=data["bath_K"],
                               incident_W=power, peak_W=power*fraction, frequency_Hz=float(ratio*np.sqrt(1000)/4e-4),
                               multiplier=gain, film_degree=8, support_degree=24, degree=20, order=16,
                               phases=64, steps=200, tolerance_K=1e-10, segments=m, margin_per_s=40000.)
            if row["status"] != "computed":
                print(m, row["status"])
                break
            rows.append(row)
        if len(rows) == 2:
            a, b = rows
            diff = np.linalg.norm(a["monodromy"]-b["monodromy"], 2)
            print(n, a["gain"], a["error"], a["upper"], a["upper"] < 1-1e-4,
                  "change", diff, diff <= a["error"]+b["error"]+1e-7, flush=True)


if __name__ == "__main__":
    compare(.12, .3, .4, 1.)
    compare(.2, .5, .6, 0.)
    for scale in (.9, .95, .98):
        compare(.2, .5, .6, scale*6.77441611)
