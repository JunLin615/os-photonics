"""Necessary ranges at discrete phases and depth nodes."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_temperature_range import screened_cycle
from os_photonics.guided_orbit_box import orbit_box


def compare(power, ratio, fraction):
    data = example()
    for degree, phases, order in ((12, 32, 8), (20, 64, 16)):
        spec = dict(pump=data["pump"], thermal=data["thermal"], bath_K=data["bath_K"],
                    frequency_Hz=float(ratio*np.sqrt(1000)/4e-4), incident_W=power,
                    peak_W=power*fraction, degree=degree, phases=phases, order=order)
        orbit = screened_cycle(**spec, tolerance_K=1e-10, steps=200, segments=256, guard_K=1e-7)
        row = orbit_box(**spec, rounds=40, guard_K=1e-6)
        boxes = row.pop("boxes")
        print(power, ratio, fraction, degree, orbit["status"], row, len(boxes), flush=True)
        if boxes:
            lo, hi = boxes[-1]
            print("width", (hi-lo).max(), "peak lower", lo.max())
        if orbit["status"] == "computed" and boxes:
            t = spec["bath_K"]+np.fft.irfft(orbit["rise_fourier_K"], n=phases, axis=0, norm="forward")
            gap = max(max((lo-t).max(), (t-hi).max()) for lo, hi in boxes)
            print("cover", gap, gap <= 1e-7 and row["status"] != "excluded")


if __name__ == "__main__":
    for fraction in (.2, .3, .4, .5, .6, .45):
        compare(.6, 1.75, fraction)
    compare(.2, 1.75, .6)
    for ratio in (.1, .5):
        compare(.6, ratio, .6)
