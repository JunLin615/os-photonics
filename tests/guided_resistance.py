"""Nodal resistance from independent series paths and pure-layer thermal decay."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_resistance import _resistance, resistance


def check():
    data = example()
    thermal = data["thermal"]
    film = thermal["cap"]
    z = np.array([0., .15, .6, .95, 1.])
    gram, time = _resistance(thermal, z)
    links = np.r_[np.diff(z)*film["thickness_m"]/film["conductivity_W_mK"],
                  film["contact_m2K_W"]+thermal["height_m"]/thermal["conductivity_W_mK"]]
    incidence = np.eye(len(z))-np.eye(len(z), k=1)
    stiffness = thermal["area_m2"]*(incidence.T/links) @ incidence
    np.testing.assert_allclose(gram @ stiffness, np.eye(len(z)), atol=1e-11)
    spec = dict(pump=dict(data["pump"], dn_dK=0., dk_dK=0.), thermal=thermal, bath_K=300.,
                incident_W=.2, peak_W=.12, frequency_Hz=data["frequency_Hz"], degree=12,
                phases=32, order=8)
    inclusion = dict(rounds=12, guard_K=1e-6, expansion_K=1e-5, inclusion_K=1e-8,
                     max_ratio=.99, segments=256, range_guard_K=1e-7)
    result = resistance(settings=spec, inclusion=inclusion, segments=32)
    assert (result["relative_source"] == 0).all()
    assert -24589.45477775 <= -1/time < -1.
    np.testing.assert_allclose(result["rate_upper_per_s"], -1/time)
    reject = dict(spec, pump=data["pump"], incident_W=.6, peak_W=.36)
    assert resistance(settings=reject, inclusion=inclusion, segments=32)["status"] == "unavailable"


if __name__ == "__main__":
    check()
