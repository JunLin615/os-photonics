"""Independent time network and optical scattering against harmonic balance."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_periodic import periodic
from os_photonics.guided_time import time_cycle, network_bound
from guided_feedback import case


def study(power, amplitude, ratio):
    spec = dict(case(8, power), frequency_Hz=ratio*1e3**.5/4e-4, peak_W=amplitude*power)
    data = example()
    r = periodic(**spec, **data["mechanics"], order=12, phases=64, coating=data["coating"])
    print(power, amplitude, ratio, r["status"])
    for n in (1, 2, 4):
        phases = 64*n
        v = time_cycle(**spec, phases=phases, subdivisions=n, support_cells=16*n)
        print(n, v["status"], v.get("residual_K"))
        if r["status"] != "computed" or v["status"] != "sampled":
            continue
        closure = network_bound(**{k: spec[k] for k in spec if k not in ("steps", "tolerance_K")},
                                subdivisions=n, support_cells=16*n, power_W=v["power_W"], radius_K=.01)
        print("closure", closure)
        t = 300+np.fft.irfft(r["temperature_rise_K"], n=phases, axis=0, norm="forward")
        change = abs(t-v["temperature_K"]).max()
        ref = r["power_W"].sum(axis=1)[1:3]
        delta = np.fft.rfft(v["power_W"].sum(axis=1), norm="forward")[1:3]-ref
        print("K", change, change <= .01, "W", delta, abs(delta) <= .01*abs(ref)+1e-10)


if __name__ == "__main__":
    for args in ((.2, .6, .1), (.2, .6, 1.75), (.6, .2, 1.75), (.6, .6, .1)):
        study(*args)
