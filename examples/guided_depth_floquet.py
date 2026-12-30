"""Synthetic real root comparison against finite-volume period maps."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_depth_floquet import depth_floquet, real_mode
from os_photonics.guided_floquet import floquet


def compare(power, ratio, fraction, multiplier, refine=False):
    data = example()
    shared = dict(pump=data["pump"], bath_K=data["bath_K"], incident_W=power,
                  peak_W=power*fraction, frequency_Hz=float(ratio*np.sqrt(1000)/4e-4),
                  tolerance_K=1e-10, multiplier=multiplier)
    print("W ratio fraction multiplier", power, ratio, fraction, multiplier, flush=True)
    reference = []
    for n in (8, 16):
        result = floquet(**shared, thermal=dict(data["thermal"], count=n), support_cells=n*8,
                         steps=64, phases=48, order=12, iterations=200)
        if result["status"] != "computed":
            print(result["status"])
            return
        reference.append(float(result["rate_per_s"]))
    print("volume", reference)
    center = reference[0]
    width = max(1000., .3*abs(center))
    rates = []
    grids = [(8, 32, 12, 4), (16, 64, 20, 8)]
    if refine:
        grids = [(16, 128, 12, k) for k in (8, 12, 16, 20)]
    for order, phases, degree, count in grids:
        model = depth_floquet(**shared, thermal=data["thermal"], steps=200, order=order,
                              phases=phases, degree=degree, sidebands=count)
        if model["status"] != "computed":
            print(model["status"])
            return
        row = real_mode(model["matrix"], center-width, center+width)
        print(count, row)
        if row["status"] != "candidate" or row["relative_residual"] > 1e-9:
            print("unresolved")
            rates.append(None)
        else:
            rates.append(row["rate_per_s"])
    if refine:
        for i, current in enumerate(rates):
            if current is not None and abs(current) > 1.:
                error = abs(np.array(reference)/current-1)
                print(grids[i][-1], "volume difference", error, error <= .01)
                if i and rates[i-1] is not None:
                    change = abs(rates[i-1]/current-1)
                    print("change", change, change <= .001)
        return
    coarse, fine = rates
    if fine is None or abs(fine) <= 1.:
        print("unresolved sign")
        return
    if coarse is not None:
        change = abs(coarse/fine-1)
        print("refine", change, change <= .001)
    error = abs(np.array(reference)/fine-1)
    print("volume difference", error, error <= .01)


if __name__ == "__main__":
    for w in (.04, .2):
        for r in (.1, .5, 1.75):
            compare(w, r, .6, 1.)
        compare(w, .5, .6, 40.)
    compare(.12, .3, .4, 1.)
    for scale in (.98, .99, .995):
        compare(.2, .5, .6, scale*6.77441611)
    compare(.2, .5, .6, 40., refine=True)
