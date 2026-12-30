"""Low-frequency continuous film comparison with a phase weight."""
from os_photonics.guided_cycle import example
from os_photonics.guided_phase_weight import weighted_trap


def compare(ratio):
    data = example()
    spec = dict(pump=data["pump"], thermal=data["thermal"], bath_K=300., incident_W=.6,
                peak_W=.36, frequency_Hz=ratio*1000**.5/4e-4)
    for n in (512, 2048):
        row = weighted_trap(**spec, segments=64, rounds=24, guard_K=1e-5, expansion_K=.01,
                            samples=64, order=12, cells=n, phases=n//2, iterations=6)
        print(ratio, n, row, flush=True)


if __name__ == "__main__":
    for ratio in (.1, .5, 1.75, .2, .05):
        compare(ratio)
