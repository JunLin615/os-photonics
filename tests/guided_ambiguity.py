"""Exact two-part DC norm, cell count scaling and ambiguous versus unresolved."""
import numpy as np
from os_photonics.guided_ambiguity import pair_bound


def check():
    cap = dict(thickness_m=120e-9, conductivity_W_mK=1.5, capacity_J_m3K=1.7e6, contact_m2K_W=1e-7)
    thermal = dict(area_m2=1e-8, height_m=1e-4, conductivity_W_mK=100., capacity_J_m3K=1e6, cap=cap, count=1)
    spec = dict(thermal=thermal, peak_W=.004, edges=[0., .5, 1.], first=[1.25, .75],
                second=[.75, 1.25], density_cap=1.25, error_K=.002)
    r = pair_bound(**spec)
    u = .004/1e-8*120e-9/1.5/8
    np.testing.assert_allclose(r["dc_edges_K"], [u, u/2, 0.])
    np.testing.assert_allclose(r["difference_bound_K"], u*np.sqrt(23/60))
    assert r["status"] == "ambiguous" and r["depth_gap"] == .125 and r["outer_half_gap"] == .25
    fine = pair_bound(**dict(spec, thermal=dict(thermal, count=4)))
    np.testing.assert_allclose(fine["difference_bound_K"], 2*r["difference_bound_K"])
    assert fine["status"] == "unresolved"
    for bad in (dict(first=[.5, 1.5]), dict(first=[1., .9]), dict(edges=[0., 1., .5])):
        with np.testing.assert_raises(ValueError):
            pair_bound(**dict(spec, **bad))


if __name__ == "__main__":
    check()
