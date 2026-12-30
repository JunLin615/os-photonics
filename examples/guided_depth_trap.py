"""Continuous necessary ranges and independent numerical control temperatures."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_depth_trap import depth_trap
from os_photonics.guided_shoot import shoot
from os_photonics.guided_temperature_range import screened_cycle


def compare(power, ratio=0., fraction=0.):
    data = example()
    common = dict(pump=data["pump"], thermal=data["thermal"], bath_K=300., incident_W=power)
    spec = dict(common, peak_W=power*fraction, frequency_Hz=ratio*1000**.5/4e-4)
    ref = None
    if ratio == 0.:
        row = shoot(**common, steps=512, residual_limit=1e-11)
        if row["status"] == "computed":
            ref = row["top_K"]
    else:
        row = screened_cycle(**spec, degree=20, order=16, phases=64, steps=200,
                             tolerance_K=1e-10, segments=256, guard_K=1e-7)
        if row["status"] == "computed":
            values = row["rise_fourier_K"][:, 0]
            ref = 300.+max(np.fft.irfft(values, n=8192, norm="forward"))
    for n in (64, 256):
        r = depth_trap(**spec, segments=n, rounds=24, expansion_K=.01, guard_K=1e-5)
        history = r["history"]
        print(power, ratio, fraction, n, r["status"], len(history),
              history[-1]["front_peak_K"] if history else None, r.get("margin_K"), r.get("image", {}).get("ratio"), flush=True)
        if ref is not None and history:
            slack = min(min(ref-a, b-ref) for a, b in (h["front_peak_K"] for h in history))
            print("control", ref, slack, slack >= -1e-4)


if __name__ == "__main__":
    for p in (.04, .12, .2, .6, .66, .68, .8):
        compare(p)
    for f in (.2, .3, .4, .45, .5, .6):
        compare(.6, 1.75, f)
    for ratio in (.1, .5):
        compare(.6, ratio, .6)
    compare(.12, .3, .4)
