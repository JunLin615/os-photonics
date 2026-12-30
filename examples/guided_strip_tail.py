"""Check prescribed strip thermal and support tails against additional modes."""
import numpy as np
from os_photonics.guided_strip_tail import strip_tail
from os_photonics.guided_lateral import lateral_cycle, strip_opd, strip_response
from os_photonics.guided_cycle import example
from guided_feedback import case


def study(ratio):
    spec = case(8, .2)
    spec.pop("incident_W")
    hz = ratio*1e3**.5/4e-4
    dc = .2/16*(1+.5*np.repeat([1., -1.], 8))
    r = lateral_cycle(**spec, incident_W=dc, peak_W=.2*dc, length_m=1e-4, frequency_Hz=hz,
                      modes=256, order=12, phases=64)
    q = r["power_W"]
    common = dict(thermal=spec["thermal"], length_m=1e-4)
    paths = dict(**common, frequency_Hz=hz, power_W=q, **example()["mechanics"])

    def fields(m):
        g = strip_response(**common, modes=m, strips=16, frequencies_Hz=[i*hz for i in range(13)])
        return np.einsum("fiajb,fjb->fia", g, q), strip_opd(**paths, modes=m)

    fine_t, fine_u = fields(1024)
    for m in (32, 64, 128, 256):
        row = strip_tail(**paths, modes=m)
        t, u = fields(m)
        # Difference between two finite sums is also covered by the
        # absolute tail. Compare with small floating-point allowances.
        assert np.all(abs(t-fine_t).max(axis=(1, 2)) <= row["temperature_K"]+1e-13)
        assert np.all(abs(u-fine_u).max(axis=1) <= row["opd_m"]+1e-25)
        print(ratio, m, row["cycle_K"], row["cycle_K"] <= .01, row["cycle_m"], row["cycle_m"] <= 1e-16)


if __name__ == "__main__":
    for ratio in (.1, .5):
        study(ratio)
