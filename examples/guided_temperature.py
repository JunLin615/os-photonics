"""Prescribed model-range check for the spatial fringe example."""
import numpy as np
from os_photonics.guided_temperature import guided_temperature
from guided_patch import F0, HEAT, L, K, CV, PUMP


def case(ratio, order):
    return guided_temperature(size_m=[L]*3, pump_m=[[u*L for u in r] for r in PUMP],
                              dc_W=60*HEAT, peak_W=48*HEAT, frequency_Hz=ratio*F0,
                              conductivity_W_mK=K, capacity_J_m3K=CV, order=order, divisions=256)


def check(ratio):
    primary, control = case(ratio, 64), case(ratio, 128)
    for part in ("dc", "peak"):
        key, tail = f"front_{part}_K", f"tail_{part}_K"
        assert np.max(abs(primary[key]-control[key])) <= primary[tail]+control[tail]+1e-9
    lo, hi = primary["peak_rise_K"]
    print(ratio, "unit peak rise K", lo, hi, "control", control["peak_rise_K"])
    for gain in (.001, .01, .1, 1):
        verdict = "pass" if gain*hi <= 25 else "fail" if gain*lo > 25 else "unresolved"
        print(gain, verdict, "peak K above bath", gain*lo, gain*hi)


if __name__ == "__main__":
    for r in (.95, 1.70, 1.75, 2.21, 2.97, 3.03):
        check(r)
