"""Finite-volume free thermal spectrum and backward Euler diagnostics."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_free_heat import free_heat


def compare(power, multiplier):
    data = example()
    previous = None
    for n in (8, 16, 32):
        spec = dict(pump=data["pump"], thermal=dict(data["thermal"], count=n), support_cells=8*n,
                    bath_K=data["bath_K"], incident_W=power, multiplier=multiplier,
                    tolerance_K=1e-10, steps=200)
        row = free_heat(**spec)
        fd = free_heat(**spec, difference_K=.001)
        print("W multiplier cells", power, multiplier, n, row["status"], fd["status"])
        if row["status"] != "computed" or fd["status"] != "computed":
            previous = None
            continue
        rate = row["dominant_per_s"]
        rates = row["rates_per_s"]
        resolved = max(row["relative_residual"], fd["relative_residual"]) <= 1e-8
        print("dominant /s", rate, "max symmetric /s", row["energy_rate_per_s"],
              "min real /s", rates.real.min(), "max abs Hz", max(abs(rates.imag))/(2*np.pi),
              "residuals", row["relative_residual"], fd["relative_residual"])
        sign = "growth" if rate.real > 1 else "decay" if rate.real < -1 else "unresolved"
        if rate.real != 0:
            error = abs(fd["dominant_per_s"].real-rate.real)/abs(rate.real)
            grid = abs(previous-rate.real)/abs(rate.real) if previous is not None else None
            print("FD", error, error <= .001, "grid", grid, grid is not None and grid <= .01,
                  "mode", sign if resolved else "unresolved")
        previous = rate.real
        for dt in (1e-6, 1e-7):
            gain = abs(1/(1-dt*rate))
            exact = np.exp(dt*rate.real)
            print("step s", dt, "Euler exact", gain, exact, abs(gain/exact-1) <= .01,
                  "growth missed", bool(rate.real > 1 and gain <= 1))


if __name__ == "__main__":
    for power in (.04, .2):
        for multiplier in (1., 0., 40.):
            compare(power, multiplier)
