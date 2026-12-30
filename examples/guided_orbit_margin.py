"""Check generator estimates against a separately iterated temperature orbit."""
import numpy as np
from os_photonics.guided_orbit_margin import orbit_margin
from os_photonics.guided_galerkin import _trial_space
from os_photonics.guided_cycle import example
from os_photonics.guided_temperature_range import screened_cycle


def compare(power, ratio, fraction):
    data = example()
    for degree, phases, order, n in ((12, 32, 8, 4), (20, 64, 16, 8)):
        spec = dict(pump=data["pump"], thermal=data["thermal"], bath_K=data["bath_K"],
                    frequency_Hz=float(ratio*np.sqrt(1000)/4e-4), incident_W=power,
                    peak_W=power*fraction, degree=degree, phases=phases, order=order)
        inclusion = dict(rounds=12 if power == .2 else 20, guard_K=1e-6, expansion_K=1e-5,
                         inclusion_K=1e-8, max_ratio=.99, segments=256, range_guard_K=1e-7)
        row = orbit_margin(settings=spec, inclusion=inclusion, film_degree=n,
                           support_degree=3*n, subdivisions=[32, 128, 512])
        print(power, ratio, fraction, degree, row["status"], row["orbit"]["status"], flush=True)
        if row["status"] != "evaluated":
            continue
        base = screened_cycle(**spec, steps=200, tolerance_K=1e-10, segments=256, guard_K=1e-7)
        if base["status"] != "computed":
            print("unresolved reference", base["status"])
            continue
        matrices = _trial_space(base, n, 3*n, 1., spec)["matrices"]
        for report in row["reports"]:
            k = report["segments"]
            if report["status"] != "computed":
                print(k, report["status"])
                continue
            upper = report["upper_per_s"]
            slack = []
            for offset in (0., .25, .75, 1.):
                a = matrices((np.arange(k)+offset)/k)
                actual = np.linalg.eigvalsh(.5*(a+a.transpose(0, 2, 1)))[:, -1]
                slack.append(min(upper-actual))
            print(k, "instant", upper.max(), upper.max() < -1., "cycle", upper.mean(),
                  upper.mean() < -1., "slack", min(slack), min(slack) >= -1e-4)


if __name__ == "__main__":
    for fraction in (.2, .3, .4, .5, .6, .45):
        compare(.6, 1.75, fraction)
    compare(.2, 1.75, .6)
    for ratio in (.1, .5):
        compare(.6, ratio, .6)
