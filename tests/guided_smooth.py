"""Unequal strips against sums on a common fine grid."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_smooth import smooth_bound
from os_photonics.guided_lateral import lateral_cycle, strip_response, strip_opd, strip_bands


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
    shape = dict(thermal=thermal, length_m=1e-4, modes=20, frequency_Hz=1e5,
                 power_W=row["power_W"], edges=edges)
    paths = strip_opd(**shape, **data["mechanics"], cosine=True)
    opts = dict(bath_K=300., coating=data["coating"], mechanics=data["mechanics"],
                samples=16, orders=[1, -1, 2, -2])
    for count in (11, 257):
        v = strip_bands(**shape, **opts, midpoints=count)
        pts = (np.arange(count)+.5)/count
        expected = paths @ np.cos(np.outer(np.pi*np.arange(21), pts))
        np.testing.assert_allclose(v["opd_m"], expected, atol=1e-24, rtol=1e-12)
        mirror = strip_bands(**dict(shape, edges=1-np.array(edges[::-1]),
                              power_W=row["power_W"][:, ::-1]), **opts, midpoints=count)
        for k in ("total", "common_total", "change"):
            np.testing.assert_allclose(v[k], mirror[k][:, ::-1], atol=1e-14, rtol=0.)
    with np.testing.assert_raises(ValueError):
        strip_bands(**shape, **opts, midpoints=10)
    # With fixed absorption, only the unresolved spatial tail remains.
    spec = dict(setup, pump=dict(data["pump"], dn_dK=0., dk_dK=0.), edges=edges, modes=128)
    coarse = lateral_cycle(**spec)
    fine = lateral_cycle(**dict(spec, modes=2048))
    opts = {k: v for k, v in spec.items() if k not in ("steps", "order", "tolerance_K", "phases")}
    opts.update(power_W=coarse["power_W"], radius_K=1., phases=512, intervals=512, pump_strip=.1)
    bounds = smooth_bound(**opts)
    assert bounds["status"] == "local"
    assert bounds["spatial"]["gain"] == bounds["uniform"]["gain"] == 0.
    pts = np.r_[np.linspace(0., 1., 401), edges]
    def sample(row):
        c = row["cosine_K"]
        return np.fft.irfft(c @ np.cos(np.outer(np.pi*np.arange(c.shape[-1]), pts)),
                            n=32, axis=0, norm="forward")
    assert 1e-6 < abs(sample(fine)-sample(coarse)).max() < bounds["point_tail_K"]
    assert smooth_bound(**dict(opts, radius_K=10.))["status"] == "unresolved_range"
    with np.testing.assert_raises(ValueError):
        smooth_bound(**dict(opts, modes=0))
    for bad in ([0., .5, .5, 1.], [0., .25, .8, .9], [0., np.nan, .75, 1.]):
        with np.testing.assert_raises(ValueError):
            lateral_cycle(**setup, edges=bad)
    with np.testing.assert_raises(ValueError):
        lateral_cycle(**setup, edges=edges, independent=True)


if __name__ == "__main__":
    check()
