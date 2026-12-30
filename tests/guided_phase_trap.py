"""Signed frequency response, optical sample envelopes and uniform limits."""
import numpy as np
from scipy.linalg import expm
from os_photonics.guided_cycle import example
from os_photonics.guided_feedback import pump_jacobian
from os_photonics.guided_phase_trap import _optical, _response, phase_trap


def check():
    data = example()
    thermal = data["thermal"]
    cap = thermal["cap"]
    area = thermal["area_m2"]
    f = data["frequency_Hz"]
    watts = np.array([[.01, .03, .06, .02], [.01j, -.004+.1j, -.05j, .002],
                      [.01-.01j, .02j, -.005, .003]])
    edges, error = _response(thermal, watts, f)
    assert (error > 0).all()
    for j, source in enumerate(watts):
        s = 2j*np.pi*j*f
        matrix = np.eye(3)
        rows = [matrix[0]]
        for q in source:
            film = np.array([[0., -cap["thickness_m"]/(area*cap["conductivity_W_mK"]), 0.],
                             [-s*cap["thickness_m"]*area*cap["capacity_J_m3K"], 0., len(source)*q],
                             [0., 0., 0.]])
            matrix = expm(film/len(source)) @ matrix
            rows.append(matrix[0].copy())
        matrix[0] -= cap["contact_m2K_W"]/area*matrix[1]
        h = thermal["height_m"]
        support = np.array([[0., -h/(area*thermal["conductivity_W_mK"])],
                            [-s*h*area*thermal["capacity_J_m3K"], 0.]])
        bath = (expm(support) @ matrix[:2])[0]
        ref = np.array(rows) @ [-bath[2]/bath[0], 0., 1.]
        np.testing.assert_allclose(ref, edges[j], rtol=1e-10, atol=0.)

    temp = np.array([np.tile([303., 316.], 32), np.linspace(320., 300., 64)])
    lo, hi = _optical(data["pump"], temp)
    for t, a, z in zip(temp, lo, hi):
        q, _ = pump_jacobian(**data["pump"], temperature_K=t)
        assert np.all((a <= q) & (q <= z))

    common = dict(pump=data["pump"], thermal=thermal, bath_K=300., frequency_Hz=f,
                  incident_W=.6, segments=64, rounds=24, guard_K=1e-5, expansion_K=.01,
                  samples=64, order=12, cells=512, phases=256)
    assert phase_trap(**common, peak_W=.12)["status"] == "unique_in_box"
    assert phase_trap(**common, peak_W=.27)["status"] == "unresolved_overlap"
    assert phase_trap(**common, peak_W=.36)["status"] == "excluded"
    with np.testing.assert_raises(ValueError):
        phase_trap(**dict(common, cells=511), peak_W=.36)


if __name__ == "__main__":
    check()
