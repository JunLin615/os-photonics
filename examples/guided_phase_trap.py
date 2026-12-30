"""Phase-resolved continuous film checks and separate sampled controls."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_phase_trap import phase_trap
from os_photonics.guided_temperature_range import screened_cycle


def compare(power, ratio, fraction):
    data = example()
    spec = dict(pump=data["pump"], thermal=data["thermal"], bath_K=300., incident_W=power,
                peak_W=power*fraction, frequency_Hz=ratio*1000**.5/4e-4)
    row = screened_cycle(**spec, degree=20, order=16, phases=64, steps=200,
                         tolerance_K=1e-10, segments=256, guard_K=1e-7)
    for n in (512, 2048):
        r = phase_trap(**spec, segments=64, rounds=24, guard_K=1e-5, expansion_K=.01,
                       samples=64, order=12, cells=n, phases=n//2)
        print(power, ratio, fraction, n, r, flush=True)
        if row["status"] == "computed" and "front_peak_K" in r:
            values = row["rise_fourier_K"][:, 0]
            ref = 300.+max(np.fft.irfft(values, n=8192, norm="forward"))
            a, b = r["front_peak_K"]
            print("control", ref, min(ref-a, b-ref), min(ref-a, b-ref) >= -1e-4)


if __name__ == "__main__":
    for f in (.2, .3, .4, .45, .5, .6):
        compare(.6, 1.75, f)
    for ratio in (.1, .5):
        compare(.6, ratio, .6)
    compare(.12, .3, .4)
