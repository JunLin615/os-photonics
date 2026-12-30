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


def buried():
    spec = dict(support_argument=0., support_resistance=.5, lateral_per_m2=0.,
                omega=0., thickness_m=.1, conductivity_W_mK=2., capacity_J_m3K=1.,
                contact_m2K_W=.25, slices=3)
    contact = cap_response(**spec, source_depth_m=.1)
    np.testing.assert_allclose(list(contact["slices_m2K_W"]), .75)
    for depth in (-1., .11):
        try:
            cap_response(**spec, source_depth_m=depth)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid source depth")
    # A deep internal source in an optically thick thermal mode stays finite.
    with np.errstate(over="raise", invalid="raise"):
        deep = cap_response(**dict(spec, support_argument=1e6, lateral_per_m2=1e12),
                            source_depth_m=.05)
        np.testing.assert_allclose(list(deep["slices_m2K_W"]), [0., 1.5e-11, 0.], atol=1e-22)


def volume():
    data = dict(support_argument=0., support_resistance=.5, lateral_per_m2=0.,
                omega=0., thickness_m=.1, conductivity_W_mK=2., capacity_J_m3K=1.,
                contact_m2K_W=.25, slices=3)
    for bad in ([], [-.1, 1.1], [.5], [True]):
        try:
            cap_response(**data, source_fractions=bad)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid volume source")
    dc = cap_response(**data, source_fractions=[1.])
    np.testing.assert_allclose([dc["top_m2K_W"], dc["mean_m2K_W"]], [.775, .75+.05/3])
    with np.errstate(over="raise", invalid="raise"):
        deep = cap_response(**dict(data, support_argument=1e6, lateral_per_m2=1e12),
                            source_fractions=[0., 1., 0.])
    np.testing.assert_allclose(deep["mean_m2K_W"], 5e-12, rtol=1e-12)
    np.testing.assert_allclose(list(deep["slices_m2K_W"]), [2.25e-16, 1.5e-11-4.5e-16, 2.25e-16])
    # Integrate the sheet Green function. Split at every source and receiver edge.
    nodes, weights = np.polynomial.legendre.leggauss(12)
    for omega in (0., 13., 2300.):
        case = dict(data, support_argument=.2+.1j, lateral_per_m2=11., omega=omega)
        def values(**source):
            r = cap_response(**case, **source)
            return np.array([r["flux_ratio"], r["top_m2K_W"], r["mean_m2K_W"],
                             *r["slices_m2K_W"]])
        reference = sum(w*values(source_depth_m=.1*(j+(x+1)/2)/6)*([.3,.7][j//3]/6)
                        for j in range(6) for x, w in zip(nodes.tolist(), weights.tolist()))
        np.testing.assert_allclose(values(source_fractions=[.3, .7]), reference, rtol=1e-11)


if __name__ == "__main__":
    check()
    buried()
    volume()
