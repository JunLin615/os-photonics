"""Inspect accepted or first rejected periodic film temperatures without extrapolation."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_depth_cycle import depth_cycle
from os_photonics.guided_temperature_range import extrema


def compare(power, ratio, fraction):
    data = example()
    lo, hi = data["pump"]["valid_K"]
    for degree, phases, order in ((12, 32, 8), (20, 64, 16)):
        row = depth_cycle(pump=data["pump"], thermal=data["thermal"], bath_K=data["bath_K"],
                          frequency_Hz=float(ratio*np.sqrt(1000)/4e-4), incident_W=power,
                          peak_W=power*fraction, tolerance_K=1e-10, steps=200, degree=degree,
                          phases=phases, order=order)
        print("W ratio fraction degree", power, ratio, fraction, degree, row["status"],
              row.get("iterations"), row.get("temperature_interval_K"))
        rise = row.get("rejected_rise_fourier_K", row.get("rise_fourier_K"))
        if rise is None:
            print("no update")
            continue
        # Independent off-grid evaluation by barycentric interpolation in depth.
        from scipy.interpolate import BarycentricInterpolator
        x = np.cos(np.pi*np.arange(degree+1)/degree)
        weights = (-1.)**np.arange(degree+1)
        weights[[0, -1]] *= .5
        depth = np.cos(np.pi*(np.arange(513)+.5)/513)
        values = BarycentricInterpolator(x, rise, axis=1, wi=weights)(depth)
        values[1:] *= 2.
        times = 2*np.pi*(np.arange(513)+.5)/513
        check = data["bath_K"]+(np.exp(1j*np.outer(times, np.arange(order+1))) @ values).real
        for n in (64, 256):
            r = extrema(rise_fourier_K=rise, bath_K=data["bath_K"], segments=n)
            a, b = r["minimum_K"]
            c, d = r["maximum_K"]
            state = "unresolved"
            if b < lo-1e-7 or c > hi+1e-7:
                state = "outside"
            elif a > lo+1e-7 and d < hi-1e-7:
                state = "inside"
            print(n, state, "width", max(b-a, d-c) <= .001,
                  "cover", check.min() >= a-1e-8 and check.max() <= d+1e-8, r)


if __name__ == "__main__":
    for power in (.2, .6):
        for ratio in (.1, .5, 1.75):
            for fraction in (.01, .2, .6):
                compare(power, ratio, fraction)
    compare(.12, .3, .4)
