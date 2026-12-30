"""Thermal fixed-point inclusion and deliberate failures."""
from os_photonics.guided_cycle import example
from os_photonics.guided_orbit_box import fixed_point


def check():
    data = example()
    spec = dict(pump=data["pump"], thermal=data["thermal"], bath_K=300., incident_W=.6,
                peak_W=.27, frequency_Hz=data["frequency_Hz"], degree=12, phases=32, order=8,
                rounds=20, guard_K=1e-6, expansion_K=1e-5, inclusion_K=1e-8,
                max_ratio=.99, segments=256, range_guard_K=1e-7)
    result = fixed_point(**spec)
    assert result["status"] == "unique_discrete" and result["in_range"]
    assert fixed_point(**dict(spec, max_ratio=.01))["status"] == "unresolved_inclusion"
    assert fixed_point(**dict(spec, expansion_K=5.))["status"] == "unresolved_expansion"
    assert not fixed_point(**dict(spec, range_guard_K=.5))["in_range"]
    assert fixed_point(**dict(spec, peak_W=.36))["status"] == "excluded"
    cold = fixed_point(**dict(spec, pump=dict(data["pump"], dn_dK=0., dk_dK=0.)))
    assert cold["ratio"] == cold["polynomial_error_K"] == 0.


if __name__ == "__main__":
    check()
