"""Unequal strips against sums on a common fine grid."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_lateral import lateral_cycle, strip_response


def check():
    data = example()
    thermal = dict(data["thermal"], count=2)
    setup = dict(pump=data["pump"], thermal=thermal, length_m=1e-4, modes=20,
                 frequency_Hz=1e5, order=3, phases=16, steps=100, tolerance_K=1e-10, bath_K=300.,
                 incident_W=[.02, .05, .01], peak_W=[-.005, .01, .002])
    edges = [0., .125, .75, 1.]
    row = lateral_cycle(**setup, edges=edges)
    assert row["status"] == "computed"
    fine = strip_response(thermal=thermal, length_m=1e-4, strips=8, modes=20,
                          frequencies_Hz=[j*1e5 for j in range(4)])
    mix = np.repeat(np.eye(3), [1, 5, 2], axis=0)/[1, 5, 2]
    ref = np.einsum("ui,fuavb,vj,fjb->fia", mix, fine, mix, row["power_W"])
    np.testing.assert_allclose(row["temperature_rise_K"], ref, atol=1e-13, rtol=0.)
    x, w = np.polynomial.legendre.leggauss(48)
    for i, (lo, hi) in enumerate(zip(edges, edges[1:])):
        pts = lo+(hi-lo)*(1+x)/2
        values = row["cosine_K"] @ np.cos(np.outer(np.pi*np.arange(21), pts))
        np.testing.assert_allclose(values @ (w/2), ref[:, i], atol=1e-13, rtol=0.)
    for bad in ([0., .5, .5, 1.], [0., .25, .8, .9], [0., np.nan, .75, 1.]):
        with np.testing.assert_raises(ValueError):
            lateral_cycle(**setup, edges=bad)
    with np.testing.assert_raises(ValueError):
        lateral_cycle(**setup, edges=edges, independent=True)


if __name__ == "__main__":
    check()
