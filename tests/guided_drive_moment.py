"""Independent augmented heat propagation for zero-mean cells."""
import numpy as np
from scipy.linalg import expm
from os_photonics.guided_thermal_report import assess, example
from os_photonics.guided_phase_weight import _moment_limit
from os_photonics.guided_phase_trap import _optical


def check():
    data = example("weighted")
    thermal = data["thermal"]
    cap, area = thermal["cap"], thermal["area_m2"]
    rf = cap["thickness_m"]/(area*cap["conductivity_W_mK"])
    cf = cap["thickness_m"]*area*cap["capacity_J_m3K"]
    watts = np.array([[.1, .3, .6, .2], [.1j, .1-.2j, -.03, -.01j], [.2, .6j, -.1, .3+.1j]])
    for j, source in enumerate(watts):
        s = 2j*np.pi*j*data["frequency_Hz"]
        matrix = np.eye(4, dtype=complex)
        rows = [matrix[0]]
        n = len(source)
        # T, flux, cell-local offset from midpoint, one.
        for q in source:
            matrix[2] = [0., 0., 0., -.5/n]
            a = np.array([[0., -rf, 0., 0.], [-s*cf, 0., n*q, 0.],
                          [0., 0., 0., 1.], [0., 0., 0., 0.]])
            step = expm(a/(4*n))
            for _ in range(4):
                matrix = step @ matrix
                rows.append(matrix[0].copy())
        matrix[0] -= cap["contact_m2K_W"]/area*matrix[1]
        h = thermal["height_m"]
        support = np.array([[0., -h/(area*thermal["conductivity_W_mK"])],
                            [-s*h*area*thermal["capacity_J_m3K"], 0.]])
        bath = (expm(support) @ matrix[:2])[0]
        profile = np.array(rows) @ [-bath[3]/bath[0], 0., 0., 1.]
        isolated = np.zeros_like(watts)
        isolated[j] = source
        limit = _moment_limit(thermal, isolated, data["frequency_Hz"])
        if j:
            assert 2*max(abs(profile)) < limit
        else:
            np.testing.assert_allclose(max(abs(profile)), limit, rtol=1e-11, atol=0.)

    t = np.tile([304., 317.], (1, 32))
    value, gradient, second = _optical(data["pump"], t, tangent=True)
    lo, hi = _optical(data["pump"], t)
    assert np.all((lo <= value) & (value <= hi)) and np.all(second > 0)
    # Depth ordering is fixed by vacuum incidence and the film rear.
    dense = _optical(data["pump"], t.repeat(3, axis=1), tangent=True)[0]*3
    delta = (dense[:, 2::3]-dense[:, ::3])*(1.5*t.shape[1])
    assert np.all(abs(delta-gradient) <= second/(6*t.shape[1]))
    with np.testing.assert_raises(ValueError):
        assess(**dict(data, moment=True))


if __name__ == "__main__":
    check()
