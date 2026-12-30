"""Homogeneous insulated-to-bath rod, free decay and artificial growth."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_free_heat import _mesh, _spectrum, free_heat


def check():
    # A uniform chain of cell centers has a reflecting front ghost and
    # an odd rear ghost. Each mode is a cosine sampled at half-integers.
    for count in (8, 16, 32):
        material = dict(conductivity_W_mK=3., capacity_J_m3K=4.)
        dx = .2/count
        thermal = dict(**material, height_m=.2, count=count, area_m2=.7,
                       cap=dict(**material, thickness_m=.2, contact_m2K_W=0.))
        capacities, links = _mesh(thermal, count)
        modes = _spectrum(capacities, links, np.zeros((count, count)))
        angles = np.pi*(np.arange(4)+.5)/(2*count)
        exact = -4*(3./4.)*np.sin(angles/2)**2/dx**2
        np.testing.assert_allclose(np.sort(modes["rates_per_s"])[::-1][:4], exact, atol=0., rtol=1e-7)
        shape = np.cos(angles[0]*(np.arange(2*count)+.5))
        np.testing.assert_allclose(modes["mode_K"]/modes["mode_K"][0], shape/shape[0], atol=1e-10)

    data = example()
    spec = dict(thermal=dict(data["thermal"], count=8), pump=data["pump"], bath_K=300.,
                support_cells=64, steps=200, tolerance_K=1e-10, incident_W=.2)
    a, b, c = [free_heat(**spec, multiplier=v) for v in (0., 1., 40.)]
    fd = free_heat(**spec, difference_K=.001)
    for row in (a, b, c, fd):
        assert row["status"] == "computed" and row["relative_residual"] < 1e-8
        assert row["dominant_per_s"].real <= row["energy_rate_per_s"]+1e-3
    assert a["dominant_per_s"].real < b["dominant_per_s"].real < -1
    assert b["energy_rate_per_s"] < 0 < c["dominant_per_s"].real
    np.testing.assert_allclose(fd["dominant_per_s"], b["dominant_per_s"], rtol=.001)
    assert free_heat(**spec, difference_K=5.)["status"] == "unresolved_derivative_range"
    assert free_heat(**dict(spec, incident_W=2.))["status"] == "unresolved_range"


if __name__ == "__main__":
    check()
