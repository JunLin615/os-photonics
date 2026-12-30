"""All-phase contraction of a finite-dimensional periodic thermal model."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_contraction import contraction


def compare(power, ratio, fraction, gain):
    data = example()
    print("W ratio fraction multiplier", power, ratio, fraction, gain, flush=True)
    for n in (32, 128, 512):
        row = contraction(pump=data["pump"], thermal=data["thermal"], bath_K=data["bath_K"],
                          incident_W=power, peak_W=power*fraction, frequency_Hz=float(ratio*np.sqrt(1000)/4e-4),
                          multiplier=gain, film_degree=8, support_degree=24, degree=20, order=16,
                          phases=64, steps=200, tolerance_K=1e-10, segments=n)
        if row["status"] != "computed":
            print(n, row["status"])
            continue
        upper = row["upper_per_s"]
        slack = []
        for offset in (0., .25, .75, 1.):
            a = row["matrices"]((np.arange(n)+offset)/n)
            actual = np.linalg.eigvalsh(.5*(a+a.transpose(0, 2, 1)))[:, -1]
            slack.append(min(upper-actual))
        mid = max(row["mid_per_s"])
        avg = row["average_upper_per_s"]
        print(n, "max mid upper average", mid, max(upper), avg,
              "instant", "contracts" if max(upper) < -1 else "expands" if mid > 1 else "unresolved",
              "cycle", avg < -1, "min slack", min(slack), min(slack) >= -1e-4)


if __name__ == "__main__":
    for power in (.04, .2):
        for ratio in (.1, .5, 1.75):
            compare(power, ratio, .6, 1.)
    compare(.12, .3, .4, 1.)
    compare(.04, .5, .6, 40.)
    compare(.2, .5, .6, 0.)
    for scale in (.8, .9, .95, .98, .99, .995):
        compare(.2, .5, .6, scale*6.77441611)
