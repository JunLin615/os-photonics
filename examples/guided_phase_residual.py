"""Separate maxima versus phase-paired sensitivity and residual allowances."""
from os_photonics.guided_cycle import example
from os_photonics.guided_phase_weight import weighted_trap


def compare(ratio, fraction):
    data = example()
    spec = dict(pump=data["pump"], thermal=data["thermal"], bath_K=300., incident_W=.6,
                peak_W=.6*fraction, frequency_Hz=ratio*1000**.5/4e-4)
    for n in (512, 2048):
        common = dict(spec, segments=64, rounds=24, guard_K=1e-5, expansion_K=.01,
                      samples=64, order=12, cells=n, phases=n//2)
        old = weighted_trap(**common, iterations=6)
        new = weighted_trap(**common, iterations=60, phase_residual=True)
        print(ratio, fraction, n, old["status"], new, flush=True)
        if "front_peak_K" in old and "front_peak_K" in new:
            a, b = old["front_peak_K"]
            c, d = new["front_peak_K"]
            print("overlap", min(b, d)-max(a, c), max(a, c) <= min(b, d))


if __name__ == "__main__":
    for ratio in (.1, .5, 1.75, .2, .05, .04, .08):
        compare(ratio, .6)
    for fraction in (.2, .45):
        compare(1.75, fraction)
