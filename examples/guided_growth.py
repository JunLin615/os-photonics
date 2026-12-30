"""Real multiplier growth and sign sensitivity for a fixed orbit."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_period_bound import period_bound
from os_photonics.guided_galerkin import galerkin
from os_photonics.guided_growth import growth


def largest(matrix):
    roots = np.linalg.eigvals(matrix)
    return max((float(v.real) for v in roots if v.imag == 0 and v.real > 0), default=None)


def compare(power, ratio, fraction, gain):
    data = example()
    print("W ratio fraction multiplier", power, ratio, fraction, gain, flush=True)
    settings = dict(pump=data["pump"], thermal=data["thermal"], bath_K=data["bath_K"],
                    incident_W=power, peak_W=power*fraction, frequency_Hz=float(ratio*np.sqrt(1000)/4e-4),
                    multiplier=gain, film_degree=8, support_degree=24, degree=20, order=16,
                    phases=64, steps=200, tolerance_K=1e-10)
    for n in (128, 512, 2048):
        row = period_bound(**settings, segments=n, margin_per_s=40000.)
        refined = galerkin(**settings, time_steps=2*n)
        if row["status"] != "computed" or refined["status"] != "computed":
            print(n, row["status"], refined["status"])
            continue
        root = largest(row["monodromy"])
        fine = largest(refined["monodromy"])
        if root is None or fine is None:
            print(n, "unresolved real root")
            continue
        lo, hi = .99*root, 1.01*root
        result = growth(row["monodromy"], float(row["error"]), margin=.0001, bracket=(lo, hi))
        print(n, root, fine, float(row["error"]), result, "contains", lo < fine < hi, flush=True)


if __name__ == "__main__":
    compare(.12, .3, .4, 1.)
    for scale in (.95, .98, .99, .995):
        compare(.2, .5, .6, scale*6.77441611)
    for power in (.04, .2):
        compare(power, .5, .6, 40.)
