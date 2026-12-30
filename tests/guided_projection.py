"""Constant carrier limit and nonuniform DC refinement."""
import numpy as np
from os_photonics.guided_projection import projected_return


def check():
    cap = dict(thickness_m=110e-9, conductivity_W_mK=2., capacity_J_m3K=1e6,
               contact_m2K_W=1e-7, source_fractions=[.3, .7], slices=3)
    patch = dict(size_m=[1e-4]*3, pump_m=[[1e-5, 5e-5], [2e-5, 6e-5]], conductivity_W_mK=100.,
                 capacity_J_m3K=1e6, E_Pa=1e6, nu=.2, alpha_per_K=1e-8, density_kg_m3=1000.,
                 mass_per_s=3e4, frequency_Hz=50000., orders=[18, 21], thermal_cap=cap)
    coating = dict(wavelength_nm=610., substrate_n=1.5, reference_K=300., valid_K=[290., 310.],
                   layers=[dict(n=1.85, dn_dK=.0001, expansion_per_K=.00002, thickness_nm=110/3)]*3)
    def values(m, dc):
        r = projected_return(patch=patch, coating=coating, probe_m=[[1e-5, 8e-5], [0., 7e-5]],
                             bath_K=300., heat_W=[dc, .004], force_N=[0., 1e-10], quadrature=m)
        return np.array([[[r[method][s][k] for k in ("support", "coating", "total")]
                          for s in ("positive", "negative")] for method in ("raw", "corrected")])
    low, high = values(1, 0.), values(48, 0.)
    assert abs(low[0]-high[0]).max() > 1e-7
    np.testing.assert_allclose(low[1], high[0], atol=1e-17)
    a, b = values(8, .005)
    truth = values(48, .005)[0]
    assert np.max(abs(b-truth)) < .01*np.max(abs(a-truth))
    cap["slices"] = 4
    try:
        values(1, 0.)
    except ValueError:
        pass
    else:
        raise AssertionError("inconsistent thermal and optical grids")


if __name__ == "__main__":
    check()
