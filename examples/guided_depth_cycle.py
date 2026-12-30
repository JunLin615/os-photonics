"""Finite modulation compared with a differential response."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_depth_cycle import depth_cycle
from os_photonics.guided_depth_harmonic import depth_harmonic
from os_photonics.guided_shoot import shoot
from guided_depth_harmonic import LIMITS, constant


def values(row):
    return np.array([row[k] for k in ("top_K", "absorbed_W", "support_W")])


def compare(power, ratio, fraction):
    data = example()
    base = dict(thermal=data["thermal"], pump=data["pump"], incident_W=power, bath_K=data["bath_K"])
    hz = float(ratio*np.sqrt(1000)/4e-4)
    peak = power*fraction
    settings = dict(base, frequency_Hz=hz, peak_W=peak, tolerance_K=1e-10, steps=200)
    grids = [dict(degree=d, phases=p, order=o) for d, p, o in ((12, 32, 8), (20, 64, 16))]
    a, b = [depth_cycle(**settings, **grid) for grid in grids]
    print("W ratio fraction", power, ratio, fraction, a["status"], b["status"])
    if not a["status"] == b["status"] == "computed":
        for row in (a, b):
            print(row.get("temperature_interval_K"))
        return
    linear = depth_harmonic(**base, frequency_Hz=hz, peak_W=peak, nodes=33, tolerance=1e-9, max_nodes=2049)
    dc = shoot(**base, steps=512, residual_limit=1e-11)
    result = values(b)
    print("K W W", result[:, :3], "range", b["temperature_interval_K"], "iterations", b["iterations"],
          "residual K", b["residual_K"], "balance W", max(abs(b["optical_defect_W"])),
          max(abs(b["thermal_defect_W"])))
    if dc["status"] == "computed":
        print("DC drift", result[:, 0].real-[dc["top_K"], dc["absorbed_W"], dc["absorbed_W"]])
    delta = abs(values(a)[:, 1]-result[:, 1])
    print("grid", delta, delta <= LIMITS)
    if linear["status"] == "computed":
        diff = abs(result[:, 1]-values(linear))
        print("linear", diff, diff <= LIMITS+.01*abs(values(linear)))
    else:
        print("linear", linear["status"])
    if fraction == .6:
        cold = dict(base, pump=dict(base["pump"], dn_dK=0., dk_dK=0.))
        fixed = depth_cycle(**dict(settings, pump=cold["pump"]), **grids[1])
        if fixed["status"] == "computed":
            delta = abs(values(fixed)[:, 1]-constant(cold, hz, peak))
            print("fixed", delta, delta <= LIMITS)
        else:
            print("fixed", fixed["status"])


if __name__ == "__main__":
    for amplitude in (.01, .2, .6):
        for power in (.04, .2):
            for ratio in (.1, .5, 1.75):
                compare(power, ratio, amplitude)
    compare(.6, 1.75, .6)
