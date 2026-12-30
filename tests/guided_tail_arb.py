"""Check the combined, signed support profile by matrix exponentials."""
from flint import ctx
import numpy as np
from scipy.linalg import expm
from os_photonics.guided_ramp_arb import _pair, check
from os_photonics.guided_recovery import _memory
from os_photonics.guided_thermal_report import example


def run():
    thermal = example("weighted")["thermal"]
    cap = thermal["cap"]
    tau = _memory(thermal)
    profiles = []
    for r in (1.2/tau, 11.2/tau):
        def solution(layer, width, v):
            matrix = np.array([[0., -1/layer["conductivity_W_mK"]],
                               [r*layer["capacity_J_m3K"], 0.]])
            return np.array([expm(x*matrix)@v for x in np.linspace(0., width, 257)])
        film = solution(cap, cap["thickness_m"], [1., 0.])
        rear, flux = film[-1]
        support = solution(thermal, thermal["height_m"], [rear-flux*cap["contact_m2K_W"], flux])
        assert support[-1, 0] > 0
        profiles.append(np.r_[film[:, 0], support[:, 0]])
    assert min(profiles[1]) < 0
    target = np.r_[np.ones(257), np.linspace(1., 0., 257)]
    pairs = _pair()
    assert [p[0] for p in pairs] == [95, 100]
    for _, a, b, _ in pairs:
        assert min(float(a)*profiles[0]+float(b)*profiles[1]-target) > 0.
    with np.testing.assert_raises(ValueError):
        check(64, paired=True)


if __name__ == "__main__":
    with ctx.workprec(96):
        run()
