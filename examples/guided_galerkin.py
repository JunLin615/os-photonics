"""Synthetic film growth rates and sensitivity to discretization."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_galerkin import galerkin
from os_photonics.guided_floquet import floquet


def compare(power, ratio, fraction, multiplier):
    data = example()
    shared = dict(pump=data["pump"], bath_K=data["bath_K"], incident_W=power,
                  peak_W=power*fraction, frequency_Hz=float(ratio*np.sqrt(1000)/4e-4),
                  tolerance_K=1e-10, multiplier=multiplier)
    print("W ratio fraction multiplier", power, ratio, fraction, multiplier, flush=True)
    rates = []
    for n, degree in ((4, 12), (8, 20)):
        settings = dict(shared, thermal=data["thermal"], steps=200, degree=degree, order=16,
                        phases=64, film_degree=n, support_degree=3*n)
        pair = [galerkin(**settings, time_steps=k) for k in (64, 128)]
        if any(a["status"] != "computed" for a in pair):
            print("unresolved", [a["status"] for a in pair])
            return
        a, b = [float(r["rate_per_s"]) for r in pair]
        if min(abs(a), abs(b)) <= 1.:
            print("unresolved sign", a, b)
            return
        print(n, "rates", a, b, "step", abs(a/b-1), abs(a/b-1) <= .001)
        rates.append(b)
        if multiplier == 40.:
            shifted = galerkin(**settings, time_steps=128, start_cycles=.5)
            if shifted["status"] == "computed":
                error = abs(shifted["rate_per_s"]/b-1)
                print("start", error, error <= .001)
            else:
                print("start", shifted["status"])
    change = abs(rates[0]/rates[1]-1)
    print("spatial", change, change <= .01)
    if multiplier == 0:
        error = abs(rates[1]/-24589.45477775-1)
        print("analytic", error, error <= 1e-5)
    ref = floquet(**shared, thermal=dict(data["thermal"], count=16), support_cells=128,
                  steps=64, phases=48, order=12, iterations=200)
    if ref["status"] == "computed":
        delta = abs(rates[1]/ref["rate_per_s"]-1)
        print("cell", ref["rate_per_s"], delta, delta <= .01)
    else:
        print("cell", ref["status"])


if __name__ == "__main__":
    for w in (.04, .2):
        for r in (.1, .5, 1.75):
            compare(w, r, .6, 1.)
        compare(w, .5, .6, 40.)
    compare(.12, .3, .4, 1.)
    for scale in (.98, .99, .995):
        compare(.2, .5, .6, scale*6.77441611)
    compare(.2, .5, .6, 0.)
