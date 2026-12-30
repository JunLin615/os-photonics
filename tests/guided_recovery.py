"""Free-mode analytic control and an independent thermal network integral."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_recovery import recovery, _memory, weighted_recovery


def check():
    data = example()
    material = dict(capacity_J_m3K=1., conductivity_W_mK=1.)
    board = dict(material, area_m2=1., height_m=.6,
                 cap=dict(material, thickness_m=.4, contact_m2K_W=0.))
    pump = dict(data["pump"], thickness_nm=4e8, wavelength_nm=532*4e8/101, dn_dK=0., dk_dK=0.)
    common = dict(thermal=board, pump=pump, frequency_Hz=.1, bath_K=305.,
                  incident_W=.1, peak_W=.02, segments=16, rounds=4,
                  guard_K=1e-5, expansion_K=.1, cells=64, order=4, samples=16, phases=32,
                  rates_per_s=[1., 1.99, 2., 2.5])
    row = recovery(**common, initial_K=.0001)
    assert row["memory_s"] == .5 and row["orbit"]["ratio"] == 0
    assert [c["status"] for c in row["checks"]] == ["decay", "decay", "unresolved_rate", "unresolved_rate"]
    # Unit slab free mode cos(pi x/2) with fixed back and insulated front.
    time = np.linspace(0., 10., 201)
    exact = .0001*np.exp(-np.pi**2*time/4)
    for c in row["checks"][:2]:
        assert np.all(exact <= c["envelope_K"]*np.exp(-c["rate_per_s"]*time))
    assert recovery(**common, initial_K=.01)["checks"][1]["status"] == "unresolved_margin"

    shifted = weighted_recovery(**common, initial_K=.0001, iterations=6, weight_steps=3)
    assert shifted["status"] == "computed"
    assert [c["status"] for c in shifted["checks"]] == ["decay", "decay",
                                                          "unresolved_memory", "unresolved_memory"]
    for c in shifted["checks"][:2]:
        assert c["shifted_ratio"] == 0.
        assert np.all(exact <= c["film_envelope_K"]*np.exp(-c["rate_per_s"]*time))
        assert c["film_envelope_K"] <= c["support_envelope_K"]

    small = weighted_recovery(**common, initial_K=.01, iterations=6, weight_steps=3)
    assert small["independent_rates_per_s"] == [1.]
    assert small["joint_rates_per_s"] == [1., 1.99]
    large = weighted_recovery(**common, initial_K=.1, iterations=6, weight_steps=3)
    assert not large["joint_rates_per_s"] and not large["independent_rates_per_s"]

    # Integrate the finite-volume thermal semigroup on uniform initial data.
    thermal = data["thermal"]
    cap, area = thermal["cap"], thermal["area_m2"]
    for n in (8, 32):
        depths = np.repeat([cap["thickness_m"], thermal["height_m"]], n)/n
        k = np.repeat([cap["conductivity_W_mK"], thermal["conductivity_W_mK"]], n)
        capacity = np.repeat([cap["capacity_J_m3K"], thermal["capacity_J_m3K"]], n)*depths*area
        half = .5*depths/(area*k)
        links = half+np.r_[half[1:], 0.]
        links[n-1] += cap["contact_m2K_W"]/area
        diff = np.eye(2*n)-np.eye(2*n, k=1)
        integral = np.linalg.solve(diff.T @ np.diag(1/links) @ diff, capacity)
        np.testing.assert_allclose(max(integral), _memory(thermal), atol=0., rtol=1e-10)
    with np.testing.assert_raises(ValueError):
        recovery(**common, initial_K=-.001)


if __name__ == "__main__":
    check()
