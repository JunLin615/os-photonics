"""Off-grid positive thermal atoms and a single-tone impossible impedance."""
import numpy as np
from os_photonics.guided_spectrum import thermal_spectrum


def check():
    def exact(f):
        s = 2j*np.pi*np.array(f)
        return 3/(1+.11*s)+5/(1+.32*s)
    freq, targets = [.2, 1., 4.], [.1, .6, 12.]
    args = dict(source="two atoms", dc_K_W=8., observed_Hz=freq, observed_K_W=exact(freq),
                error_K_W=[.01]*3, target_Hz=targets, scale_Hz=1., segments=128)
    r = thermal_spectrum(**args)
    assert r["status"] == "witnessed"
    weights = np.array(r["resistance_K_W"])
    tau = np.array(r["time_s"])
    assert min(weights) > 0 and min(tau) > 0 and abs(weights.sum()-8.) < 1e-13
    values = (1/(1+2j*np.pi*np.outer(freq, tau))) @ weights
    assert abs(values.real-exact(freq).real).max() <= .01
    assert abs(values.imag-exact(freq).imag).max() <= .01
    for row, value in zip(r["targets"], exact(targets)):
        lo, hi = row["real_K_W"]
        assert lo <= value.real <= hi
        lo, hi = row["imag_K_W"]
        assert lo <= value.imag <= hi
    bad = thermal_spectrum(**dict(args, observed_Hz=[1.], observed_K_W=[7.9-3j], error_K_W=[.01]))
    assert bad["status"] == "incompatible" and bad["margin"] > 0
    weak = thermal_spectrum(**dict(args, segments=2))
    assert weak["status"] == "outer"
    with np.testing.assert_raises(ValueError):
        thermal_spectrum(**dict(args, target_Hz=[0.]))


if __name__ == "__main__":
    check()
