"""Independent eigenfunction control for a sustained film source."""
import numpy as np
from os_photonics.guided_thermal_report import example
from os_photonics.guided_plateau import _increment, plateau


def check():
    # Continuous unit slab with no contact resistance, heating rate
    # 1 K/s on the first 40% only. Steady solution there is .32-x²/2.
    thermal = dict(area_m2=1., height_m=.6, conductivity_W_mK=1., capacity_J_m3K=1.,
                   cap=dict(thickness_m=.4, conductivity_W_mK=1., capacity_J_m3K=1., contact_m2K_W=0.))
    times = np.array([.01, .1, .5, 1., 2., 4.])
    k = (np.arange(200)+.5)*np.pi
    x = np.linspace(0., .4, 129)
    series = np.exp(-np.outer(times, k**2))*(2*np.sin(.4*k)/k**3)
    exact = .32-.5*x*x-series@np.cos(np.outer(k, x))
    bound = _increment(thermal, np.full(8, .05), [.5, 1., 1.5, 1.9], times)
    assert (np.diff(bound, axis=0) >= 0).all() and bound[-1].min() > .23
    for j in range(8):
        assert (bound[:, j] <= exact[:, 16*j:16*j+17].min(axis=1)).all()
    sample = example("weighted")
    case = dict(pump=sample["pump"], thermal=sample["thermal"], bath_K=300., floor_W=.6,
                segments=64, rounds=24, guard_K=1e-5, step_s=.0001, rates_per_s=[5000., 10000.])
    row = plateau(**case)
    assert row["status"] == "unresolved" and row["limit_s"] is None
    for key in ("gap_K", "lower_power_W"):
        assert (np.diff([step[key] for step in row["history"]]) >= 0).all()
    with np.testing.assert_raises(ValueError):
        plateau(**dict(case, rates_per_s=[1e6]))


if __name__ == "__main__":
    check()
