"""Analytic optical power, uniform DC heating and periodic cross-check."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_cycle_shoot import cycle_shoot, _heat, _optical
from os_photonics.guided_depth_cycle import depth_cycle


def check():
    data = example()
    thermal = data["thermal"]
    film = thermal["cap"]
    area = thermal["area_m2"]
    rf = film["thickness_m"]/(area*film["conductivity_W_mK"])
    rear = (film["contact_m2K_W"]+thermal["height_m"]/thermal["conductivity_W_mK"])/area
    x = np.linspace(0., 1., 129)[:, None]
    t, _, q = _heat(thermal, np.zeros(1), x.astype(complex))
    np.testing.assert_allclose(t, rear+.5*rf*(1-x**2))
    np.testing.assert_allclose(q, [1.])
    # A lossless slab transmits the same watts throughout its depth.
    b, n = 1., 1.5
    flux = _optical(np.full_like(x, n, dtype=complex), b, 1.)
    target = 1/(1+((n-1/n)*np.sin(n*b)/2)**2)
    np.testing.assert_allclose(flux, target, atol=2e-8, rtol=0.)

    spec = dict(thermal=thermal, pump=data["pump"], incident_W=.12, bath_K=300.,
                frequency_Hz=float(.3*np.sqrt(1000)/4e-4), peak_W=.048, tolerance_K=1e-10)
    row = cycle_shoot(**spec, steps=128, iterations=200, order=12, phases=48)
    ref = depth_cycle(**spec, steps=200, degree=20, order=16, phases=64)
    assert row["status"] == ref["status"] == "computed"
    for key, atol in zip(("top_K", "absorbed_W", "support_W"), (1e-7, 1e-9, 1e-9)):
        np.testing.assert_allclose(row[key][:3], ref[key][:3], rtol=0., atol=atol)
    assert cycle_shoot(**spec, steps=32, iterations=1, order=4, phases=16)["status"] == "unresolved_iteration"
    assert cycle_shoot(**dict(spec, incident_W=.8, peak_W=.48),
                       steps=32, iterations=100, order=4, phases=16)["status"] == "unresolved_range"


if __name__ == "__main__":
    check()
