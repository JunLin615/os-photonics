"""Frequency response from independent augmented matrix propagation."""
import numpy as np
from scipy.linalg import expm
from os_photonics.guided_cycle import example
from os_photonics.guided_thermal_trap import _surface, thermal_trap


def check():
    data = example()
    thermal = data["thermal"]
    cap = thermal["cap"]
    area = thermal["area_m2"]
    f = data["frequency_Hz"]
    s = 2j*np.pi*f
    source = np.array([.01, .03, .06, .02])
    # State T, flux, 1. Apply the unknown front temperature at zero flux.
    a = np.array([[0., -cap["thickness_m"]/(area*cap["conductivity_W_mK"]), 0.],
                  [-s*cap["thickness_m"]*area*cap["capacity_J_m3K"], 0., 0.], [0., 0., 0.]])
    matrix = np.eye(3)
    for q in source:
        a[1, 2] = len(source)*q
        matrix = expm(a/len(source)) @ matrix
    matrix[0] -= cap["contact_m2K_W"]/area*matrix[1]
    h = thermal["height_m"]
    support = np.array([[0., -h/(area*thermal["conductivity_W_mK"])],
                        [-s*h*area*thermal["capacity_J_m3K"], 0.]])
    bath = (expm(support) @ matrix[:2])[0]
    dc, harmonic = _surface(thermal, source, f)
    np.testing.assert_allclose(harmonic, -bath[2]/bath[0], rtol=1e-11)
    assert abs(harmonic) < dc
    row = thermal_trap(pump=data["pump"], thermal=thermal, bath_K=300., incident_W=.8,
                       peak_W=0., frequency_Hz=0., segments=64, rounds=24, guard_K=1e-5)
    assert row["status"] == "excluded" and row["history"][-1]["front_peak_K"][0] > 320.


if __name__ == "__main__":
    check()
