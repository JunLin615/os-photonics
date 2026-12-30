"""Mean, in-phase and quadrature errors on the synthetic periodic drive."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_phase_weight import weighted_trap
from os_photonics.guided_temperature_range import screened_cycle


def compare(fraction):
    data = example()
    spec = dict(pump=data["pump"], thermal=data["thermal"], bath_K=300., incident_W=.6,
                peak_W=.6*fraction, frequency_Hz=data["frequency_Hz"])
    ref = screened_cycle(**spec, degree=20, order=16, phases=64, steps=200,
                         tolerance_K=1e-10, segments=256, guard_K=1e-7)
    for n in (512, 2048):
        for e in (1e-4, 1e-3):
            row = weighted_trap(**spec, segments=64, rounds=24, guard_K=1e-5, expansion_K=.01,
                                samples=64, order=12, cells=n, phases=n//2, iterations=60,
                                phase_residual=True, drive_errors_W=[e, e, e])
            print(fraction, n, e, row, flush=True)
            if ref["status"] == "computed" and "front_peak_K" in row:
                value = 300.+max(np.fft.irfft(ref["rise_fourier_K"][:, 0], n=8192, norm="forward"))
                a, b = row["front_peak_K"]
                print("control", value, min(value-a, b-value), a <= value <= b)


if __name__ == "__main__":
    for f in (.2, .45, .5, .6):
        compare(f)
