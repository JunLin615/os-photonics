"""Check periodic mean, fundamental and second harmonic by independent shooting."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_cycle_shoot import cycle_shoot
from os_photonics.guided_depth_cycle import depth_cycle
from os_photonics.guided_depth_index import depth_index
from guided_depth_harmonic import LIMITS


def compare(power, ratio, fraction):
    data = example()
    base = dict(thermal=data["thermal"], pump=data["pump"], incident_W=power, bath_K=data["bath_K"])
    settings = dict(base, frequency_Hz=float(ratio*np.sqrt(1000)/4e-4), peak_W=power*fraction,
                    tolerance_K=1e-10)
    a, b, fine = [cycle_shoot(**settings, steps=n, iterations=200, order=12, phases=48) for n in (64, 128, 256)]
    c = depth_cycle(**settings, steps=200, degree=20, order=16, phases=64)
    dc = depth_index(**base, nodes=33, tolerance=1e-9, max_nodes=2049)
    print("W ratio fraction", power, ratio, fraction, a["status"], b["status"], c["status"], dc["status"])
    if not a["status"] == b["status"] == c["status"] == dc["status"] == "computed":
        return
    names = ("top_K", "absorbed_W", "support_W")
    low, high, ref = [np.array([row[k][:3] for k in names]).T for row in (a, b, c)]
    print("K W W", high, "K interval", b["temperature_interval_K"], "residual", b["residual_K"])
    for label, error in (("steps", abs(high-low)), ("cross", abs(high-ref))):
        print(label, error, error <= LIMITS)
    print("additional", fine["status"])
    if fine["status"] == "computed":
        finer = np.array([fine[k][:3] for k in names]).T
        for label, error in (("finer", abs(finer-high)), ("finer-cross", abs(finer-ref))):
            print(label, error, error <= LIMITS)
    drift = high[0].real-[dc["top_K"], dc["absorbed_W"], dc["absorbed_W"]]
    limit = LIMITS+.01*abs(high[1])
    print("neglect DC shift", drift, abs(drift) <= limit)
    print("neglect second", abs(high[2]), abs(high[2]) <= limit)


if __name__ == "__main__":
    for power in (.04, .2):
        for ratio in (.1, .5, 1.75):
            compare(power, ratio, .6)
    compare(.12, .3, .4)
