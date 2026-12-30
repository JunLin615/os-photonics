"""Free thermal perturbations with a prescribed periodic pump."""
from os_photonics.guided_cycle import example
from os_photonics.guided_recovery import recovery


def compare(power, ratio, fraction):
    data = example()
    spec = dict(pump=data["pump"], thermal=data["thermal"], bath_K=300., incident_W=power,
                peak_W=power*fraction, frequency_Hz=ratio*1000**.5/4e-4)
    for n in (512, 2048):
        result = recovery(**spec, segments=64, rounds=24, guard_K=1e-5, expansion_K=.01,
                          samples=64, order=12, cells=n, phases=n//2,
                          initial_K=.001, rates_per_s=[100, 1000, 5000, 10000])
        print(power, ratio, fraction, n, result["orbit"]["status"], result.get("available_K"),
              result.get("memory_s"), result["checks"], flush=True)


if __name__ == "__main__":
    for f in (.2, .3, .4, .45, .5, .6):
        compare(.6, 1.75, f)
    for ratio in (.1, .5):
        compare(.6, ratio, .6)
    compare(.12, .3, .4)
