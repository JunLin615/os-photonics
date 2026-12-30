"""Real multiplier growth and sign sensitivity for a fixed orbit."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_period_bound import period_bound
from os_photonics.guided_galerkin import galerkin
from os_photonics.guided_growth import growth


def largest(matrix):
    roots = np.linalg.eigvals(matrix)
    return max((float(v.real) for v in roots if v.imag == 0 and v.real > 0), default=None)


def compare(power, ratio, fraction, gain, segments=2048):
    data = example()
    print("W ratio fraction multiplier", power, ratio, fraction, gain, flush=True)
    settings = dict(pump=data["pump"], thermal=data["thermal"], bath_K=data["bath_K"],
                    incident_W=power, peak_W=power*fraction, frequency_Hz=float(ratio*np.sqrt(1000)/4e-4),
                    multiplier=gain, film_degree=8, support_degree=24, degree=20, order=16,
                    phases=64, steps=200, tolerance_K=1e-10)
    fine = galerkin(**settings, time_steps=2*segments)
    if fine["status"] != "computed":
        print(fine["status"])
        return
    refined = largest(fine["monodromy"])
    print("segments", segments)
    for blocks in ((1, 4, 16, 64) if segments == 2048 else (16,)):
        row = period_bound(**settings, segments=segments, margin_per_s=40000.*blocks, blocks=blocks)
        if row["status"] != "computed":
            print(blocks, row["status"])
            continue
        root = largest(row["monodromy"])
        if root is None or refined is None:
            print(blocks, "unresolved real root")
            continue
        print("blocks root refined error gain-upper", blocks, root, refined, row["error"], row["upper"])
        for fraction in (.01, .40):
            lo, hi = (1-fraction)*root, (1+fraction)*root
            result = growth(row["monodromy"], row["error"], margin=.0001, bracket=(lo, hi))
            if result["sign_change"] and lo > 1.0001:
                print("real growth bracket per s", settings["frequency_Hz"]*np.log([lo, hi]))
            print(fraction, "contains", lo < refined < hi, "change", result["sign_change"],
                  "growth", lo > 1.0001 and result["sign_change"], "contracts", row["upper"] < .9999,
                  flush=True)


if __name__ == "__main__":
    compare(.12, .3, .4, 1.)
    compare(.2, .5, .6, .95*6.77441611)
    for power in (.04, .2):
        compare(power, .5, .6, 40.)
    for segments in (4096, 8192):
        compare(.2, .5, .6, 40., segments)
