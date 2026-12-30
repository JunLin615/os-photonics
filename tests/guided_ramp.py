"""Analytic mode threshold, contact propagation and stepped floor checks."""
import numpy as np
from scipy.linalg import expm
from os_photonics.guided_thermal_report import example
from os_photonics.guided_plateau import _mode, plateau, _increment
from os_photonics.guided_recovery import _memory


def check():
    thermal = dict(area_m2=1., height_m=.6, conductivity_W_mK=1., capacity_J_m3K=1.,
                   cap=dict(thickness_m=.4, conductivity_W_mK=1., capacity_J_m3K=1., contact_m2K_W=0.))
    pole = np.pi**2/4
    rate = pole*(1.-1e-8)
    top = _mode(thermal, rate)
    assert abs(top-np.cos(.4*np.sqrt(rate))) < 1e-14
    assert _mode(thermal, pole*(1.+1e-8)) is None
    times = np.linspace(.01, 2., 81)
    plain = _increment(thermal, np.array([.4]), [1.], times)
    shifted = _increment(thermal, np.array([.4]), [1.], times, [(rate, top)])
    k = (np.arange(100)+.5)*np.pi
    back = .24-np.exp(-np.outer(times, k*k))@(np.sin(.8*k)/k**3)
    assert (plain <= shifted).all() and (shifted[:, 0] <= back).all()
    data = example("weighted")
    t = data["thermal"]
    cap = t["cap"]
    tau = _memory(t)
    rates = [v/tau for v in (.75, 1., 1.1, 1.2, 1.23, 1.25)]
    for r in rates:
        def transfer(layer, width):
            return expm(width*np.array([[0., -1/layer["conductivity_W_mK"]],
                                        [r*layer["capacity_J_m3K"], 0.]]))
        v = transfer(cap, cap["thickness_m"])[:, 0]
        v[0] -= v[1]*cap["contact_m2K_W"]
        rear = (transfer(t, t["height_m"])@v)[0]
        actual = _mode(t, r)
        if rear > 0:
            assert abs(v[0]-actual) < 1e-12
        else:
            assert actual is None
    case = dict(pump=data["pump"], thermal=t, bath_K=300., segments=64, rounds=24,
                guard_K=1e-5, step_s=tau, rates_per_s=[.5/tau], mode_rates_per_s=rates)
    assert plateau(**case, floor_W=.8) == plateau(**case, floor_W=[.8]*24)
    with np.testing.assert_raises(ValueError):
        plateau(**case, floor_W=[.8]*23+[.7])


if __name__ == "__main__":
    check()
