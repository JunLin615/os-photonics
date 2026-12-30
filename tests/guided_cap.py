"""Static thermal resistances, high-order stability and thin-cap limit."""
import numpy as np
from os_photonics.guided_cap import cap_response
from os_photonics.guided_patch import guided_patch


def check():
    cap = dict(thickness_m=.01, conductivity_W_mK=2., capacity_J_m3K=20., contact_m2K_W=.03)
    args = dict(size_m=[1., 2., .5], pump_m=[[0, 1], [0, 2]], probe_m=[[0, 1], [0, 2]],
                heat_W=2., force_N=1., conductivity_W_mK=5., capacity_J_m3K=15.,
                E_Pa=1e6, nu=.2, alpha_per_K=1e-6, density_kg_m3=1000., mass_per_s=.4,
                frequency_Hz=0., orders=[2, 2])
    result = guided_patch(**args, thermal_cap=cap)
    np.testing.assert_allclose([result[k] for k in ("support_front_K", "coating_mean_K", "coating_top_K")],
                               [.1, .1325, .135], rtol=1e-12)
    for hz in (0., 31.):
        case = dict(args, frequency_Hz=hz, pump_m=[[.25, .75], [.1, 1.4]], probe_m=[[0, .9], [0, 1.6]])
        thin = guided_patch(**case, thermal_cap=dict(cap, thickness_m=1e-20, contact_m2K_W=0.))
        for k, z in guided_patch(**case).items():
            np.testing.assert_allclose(thin[k], z, rtol=1e-12)
    with np.errstate(over="raise", invalid="raise"):
        thick = cap_response(support_argument=1e6, support_resistance=.1,
                             lateral_per_m2=1e12, omega=0., **cap)
    np.testing.assert_allclose(thick["top_m2K_W"], 1/2e6, rtol=1e-12)
    assert thick["flux_ratio"] == 0.
    try:
        guided_patch(**args, thermal_cap=cap, tail=True)
    except ValueError:
        pass
    else:
        raise AssertionError("bare thermal tail applied to coating")


if __name__ == "__main__":
    check()
