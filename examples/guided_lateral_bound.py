"""Full lateral series and nonlinear residual for a finite strip model."""
import numpy as np
from os_photonics.guided_lateral import lateral_cycle
from os_photonics.guided_strip_tail import lateral_bound
from os_photonics.guided_cycle import example
from guided_feedback import case


def study(ratio):
    spec = case(8, .2)
    dc = .2/16*(1+.5*np.repeat([1., -1.], 8))
    spec.update(incident_W=dc, peak_W=.2*dc, length_m=1e-4, frequency_Hz=ratio*1e3**.5/4e-4)
    check = {k: v for k, v in spec.items() if k not in ("steps", "tolerance_K")}
    fine = lateral_cycle(**spec, modes=512, order=16, phases=96)
    assert fine["status"] == "computed"
    def samples(r):
        return np.fft.irfft(r["temperature_rise_K"], n=512, axis=0, norm="forward")
    for m in (128, 256):
        row = lateral_cycle(**spec, modes=m, order=12, phases=64)
        result = lateral_bound(**check, modes=m, power_W=row["power_W"], mechanics=example()["mechanics"],
                               phases=512, radius_K=.01, pump_strip=.1)
        difference = abs(samples(fine)-samples(row)).max()
        print(ratio, m, result, "fine change", difference)
        if "gain" in result and result["gain"] < 1:
            print("pump term only", result["pump_defect_K"]/(1-result["gain"]))


if __name__ == "__main__":
    for ratio in (.1, .5):
        study(ratio)
