"""Steady limit, frozen response, growth control and unresolved cases."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_free_heat import free_heat, _mesh
from os_photonics.guided_floquet import floquet


def check():
    data = example()
    base = dict(pump=data["pump"], thermal=dict(data["thermal"], count=4),
                support_cells=32, incident_W=.2, bath_K=300., tolerance_K=1e-10)
    spec = dict(base, phases=48, order=12, frequency_Hz=4e4, iterations=200, steps=32)
    steady = free_heat(**base, steps=200)
    off = floquet(**spec, peak_W=0.)
    assert off["status"] == steady["status"] == "computed"
    np.testing.assert_allclose(off["rate_per_s"], steady["dominant_per_s"], rtol=1e-6)
    np.testing.assert_allclose(off["initial_rise_K"][:4]+300., steady["temperature_K"], atol=1e-8, rtol=0.)
    for drive in (.03, .12):
        frozen = floquet(**spec, peak_W=drive, multiplier=0.)
        assert frozen["status"] == "computed"
        # A constant symmetric generator propagates in the same normal
        # basis throughout the cycle. Compute rates from a resistor graph.
        c, r = _mesh(base["thermal"], 32)
        incidence = np.eye(len(r))-np.eye(len(r), k=1)
        scaled = incidence/np.sqrt(c)
        rate = np.linalg.eigvalsh(-(scaled.T/r) @ scaled)[-1]
        np.testing.assert_allclose(frozen["leading"], np.exp(rate/4e4), rtol=1e-7)
    row = floquet(**spec, peak_W=.12, multiplier=6.7)
    static = free_heat(**base, steps=200, multiplier=6.7)
    assert row["rate_per_s"] > 1 and static["dominant_per_s"].real < -1
    assert row["relative_residual"] <= 1e-9
    assert floquet(**dict(spec, iterations=1), peak_W=.12)["status"] == "unresolved_iteration"
    assert floquet(**dict(spec, incident_W=.8), peak_W=.48)["status"] == "unresolved_range"
    try:
        floquet(**dict(spec, phases=24), peak_W=.12)
    except ValueError:
        pass
    else:
        raise AssertionError("Nyquist admitted")


if __name__ == "__main__":
    check()
