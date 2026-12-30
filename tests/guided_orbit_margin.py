"""Check the fixed-index limit and stop at missing orbit evidence."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_orbit_margin import orbit_margin


def check():
    data = example()
    spec = dict(pump=data["pump"], thermal=data["thermal"], bath_K=300., incident_W=.6,
                peak_W=.27, frequency_Hz=data["frequency_Hz"], degree=12, phases=32, order=8)
    inclusion = dict(rounds=20, guard_K=1e-6, expansion_K=1e-5, inclusion_K=1e-8,
                     max_ratio=.99, segments=256, range_guard_K=1e-7)
    opts = dict(inclusion=inclusion, film_degree=4, support_degree=12, subdivisions=[32, 128])
    cold = dict(spec, pump=dict(data["pump"], dn_dK=0., dk_dK=0.))
    result = orbit_margin(settings=cold, **opts)
    for row in result["reports"]:
        np.testing.assert_allclose(row["upper_per_s"], -24589.45477775, rtol=1e-7)
    reject = orbit_margin(settings=dict(spec, peak_W=.36), **opts)
    assert reject["status"] == "unavailable" and reject["orbit"]["status"] == "excluded"
    assert "reports" not in reject
    uncertain = orbit_margin(settings=spec, **dict(opts, inclusion=dict(inclusion, range_guard_K=.5)))
    assert uncertain["status"] == "unavailable" and not uncertain["orbit"]["in_range"]


if __name__ == "__main__":
    check()
