"""Weak derivative, essential boundary and frozen thermal spectrum."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_galerkin import _basis, galerkin


def check():
    m, k, traces = _basis(4, False)
    np.testing.assert_allclose(m, np.diag(1/np.arange(1, 10, 2)), atol=1e-14)
    np.testing.assert_allclose(k[1, 3], 4., atol=1e-14)
    np.testing.assert_allclose(traces[0], [1., -1., 1., -1., 1.])
    _, _, traces = _basis(8, True)
    assert np.all(traces[1] == 0.)
    data = example()
    spec = {k: data[k] for k in ("pump", "thermal", "bath_K", "incident_W", "peak_W")}
    spec.update(frequency_Hz=40000., steps=200, tolerance_K=1e-10, degree=12, order=8,
                phases=32, film_degree=4, support_degree=12, time_steps=16)
    row = galerkin(**spec, multiplier=0.)
    assert row["status"] == "computed"
    np.testing.assert_allclose(row["rate_per_s"], -24589.45477775, rtol=1e-5)
    np.testing.assert_allclose(row["monodromy"], row["monodromy"].T, atol=1e-10)
    assert galerkin(**dict(spec, incident_W=.6, peak_W=.36))["status"] == "unresolved_range"
    for invalid in (dict(film_degree=7), dict(time_steps=0), dict(start_cycles=1.)):
        try:
            galerkin(**dict(spec, **invalid))
        except ValueError:
            continue
        raise AssertionError(invalid)


if __name__ == "__main__":
    check()
