"""Independent matrix exponential and reflection-recursion controls."""
import numpy as np
from scipy.linalg import expm
from os_photonics.guided_cycle import example
from os_photonics.guided_feedback import pump_jacobian
from os_photonics.guided_depth_trap import _profile, _source, depth_trap


def check():
    data = example()
    thermal = data["thermal"]
    cap = thermal["cap"]
    area = thermal["area_m2"]
    f = data["frequency_Hz"]
    source = np.array([.01, .03, .06, .02])
    dc, harmonic, a, b = _profile(thermal, source, f)
    cases = [(0., dc, a), (2j*np.pi*f, harmonic, b)]
    for shift in (100., 1000., 5000., 10000.):
        for frequency in (0., f):
            _, shifted, _, radius = _profile(thermal, source, frequency, decay=shift)
            cases.append((2j*np.pi*frequency-shift, shifted, radius))
    for s, expected, error in cases:
        matrix = np.eye(3)
        edges = [matrix[0]]
        for q in source:
            film = np.array([[0., -cap["thickness_m"]/(area*cap["conductivity_W_mK"]), 0.],
                             [-s*cap["thickness_m"]*area*cap["capacity_J_m3K"], 0., len(source)*q],
                             [0., 0., 0.]])
            for _ in range(2):
                matrix = expm(film/(2*len(source))) @ matrix
                edges.append(matrix[0].copy())
        matrix[0] -= cap["contact_m2K_W"]/area*matrix[1]
        h = thermal["height_m"]
        support = np.array([[0., -h/(area*thermal["conductivity_W_mK"])],
                            [-s*h*area*thermal["capacity_J_m3K"], 0.]])
        bath = (expm(support) @ matrix[:2])[0]
        ref = np.array(edges) @ [-bath[2]/bath[0], 0., 1.]
        np.testing.assert_allclose(ref[::2], expected, atol=0., rtol=1e-10)
        assert np.all(abs(ref[1::2]-.5*(expected[:-1]+expected[1:])) <= error+1e-12)

    temp = np.tile([303., 316.], 32)
    lo, hi, sensitivity = _source(data["pump"], temp-1., temp+1.)
    for delta in (-1., 0., 1.):
        q, jac = pump_jacobian(**data["pump"], temperature_K=temp+delta)
        assert np.all((lo <= q) & (q <= hi))
        assert np.all(abs(jac).sum(axis=1) <= sensitivity)

    common = dict(pump=data["pump"], thermal=thermal, bath_K=300.,
                  frequency_Hz=0., peak_W=0., segments=64, rounds=24, guard_K=1e-5, expansion_K=.01)
    row = depth_trap(**common, incident_W=.6)
    assert row["status"] == "unique_in_box" and row["image"]["ratio"] < 1
    assert row["history"][-1]["front_peak_K"][0] < 317.91071 < row["history"][-1]["front_peak_K"][1]
    assert depth_trap(**common, incident_W=.66)["status"] == "excluded"
    mod = dict(common, peak_W=.36, frequency_Hz=f)
    assert depth_trap(**mod, incident_W=.6)["status"] == "unresolved_overlap"
    with np.testing.assert_raises(ValueError):
        depth_trap(**mod, incident_W=.3)


if __name__ == "__main__":
    check()
