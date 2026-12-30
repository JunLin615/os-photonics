"""Independent DC limit, constant-index cancellation and second harmonics."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_depth_cycle import depth_cycle, _grid
from os_photonics.guided_shoot import shoot


def check():
    d, transform, weights = _grid(12)
    x = (1-np.cos(np.pi*np.arange(13)/12))/2
    np.testing.assert_allclose(d @ x**5, 5*x**4, atol=1e-12)
    np.testing.assert_allclose(weights @ x**10, 1/11, atol=1e-14)
    np.testing.assert_allclose(transform @ (1-2*x), np.eye(13)[1], atol=1e-14)

    data = example()
    base = dict(pump=dict(data["pump"], dn_dK=0., dk_dK=0.), thermal=data["thermal"],
                bath_K=data["bath_K"], incident_W=.2)
    ref = shoot(**base, steps=512, residual_limit=1e-11)
    settings = dict(base, degree=20, order=8, phases=32, steps=100, tolerance_K=1e-10,
                    frequency_Hz=8000., peak_W=.12)
    row = depth_cycle(**settings)
    assert row["status"] == ref["status"] == "computed"
    np.testing.assert_allclose(row["absorbed_W"][:2], ref["absorbed_W"]*np.array([1., .6]), rtol=1e-9)
    np.testing.assert_allclose(row["top_K"][0], ref["top_K"], rtol=0, atol=1e-8)
    for key in ("top_K", "absorbed_W", "support_W"):
        assert max(abs(row[key][2:])) < 1e-11
    live = dict(settings, pump=data["pump"])
    row = depth_cycle(**live)
    assert row["status"] == "computed"
    for key in ("optical_defect_W", "thermal_defect_W"):
        assert max(abs(row[key])) < 1e-11
    assert abs(row["top_K"][2]) > .01
    assert depth_cycle(**dict(live, steps=1))["status"] == "unresolved_iteration"
    assert depth_cycle(**dict(live, incident_W=.6, peak_W=.36))["status"] == "unresolved_range"
    try:
        depth_cycle(**dict(live, phases=16))
    except ValueError:
        pass
    else:
        raise AssertionError("Nyquist included")


if __name__ == "__main__":
    check()
