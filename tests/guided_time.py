"""Augmented matrix propagation and scattering-flux checks."""
import numpy as np
from scipy.linalg import expm
from os_photonics.guided_time import heat_cycle, _absorption, network_bound
from os_photonics.guided_feedback import pump_jacobian


def check():
    film = dict(thickness_m=1., conductivity_W_mK=1., capacity_J_m3K=2., contact_m2K_W=.25)
    thermal = dict(area_m2=1., height_m=1., conductivity_W_mK=2., capacity_J_m3K=3., cap=film, count=1)
    solve = heat_cycle(thermal=thermal, frequency_Hz=.2, phases=5, subdivisions=1, support_cells=1)
    np.testing.assert_allclose(solve(np.ones((5, 1))), 1.25, atol=1e-13, rtol=0.)
    # State is film and support temperature, then power and its slope.
    step = expm(np.array([[-.5, .5, .5, 0.], [1/3, -5/3, 0., 0.],
                          [0., 0., 0., 1.], [0., 0., 0., 0.]]))
    q = np.array([1., 2., .3, .1, 1.1])
    def march(start):
        state = [start]
        for i, value in enumerate(q):
            state.append(step[:2] @ np.r_[state[-1], value, q[(i+1)%5]-value])
        return np.array(state)
    initial = np.linalg.solve(np.eye(2)-np.linalg.matrix_power(step[:2, :2], 5), march([0., 0.])[-1])
    np.testing.assert_allclose(solve(q[:, None])[:, 0], march(initial)[:-1, 0], atol=1e-13, rtol=0.)
    coarse = solve(q[:, None], enclose=True)
    fine = heat_cycle(thermal=thermal, frequency_Hz=.2, phases=40, subdivisions=1, support_cells=1)
    fraction = np.arange(8)/8
    ramps = q[:, None]+(np.roll(q, -1)-q)[:, None]*fraction
    precise = fine(ramps.reshape(-1, 1)).reshape(-1, 8)
    at = coarse["rise_K"]
    chord = at+(np.roll(at, -1, axis=0)-at)*fraction
    np.testing.assert_allclose(precise[:, 0], at[:, 0], atol=1e-13, rtol=0.)
    assert np.all(abs(precise-chord) <= coarse["margin_K"]+1e-13)
    pump = dict(reference_K=300., valid_K=[300., 320.], substrate_n=1.52, wavelength_nm=532.,
                thickness_nm=120., n=[2.1, .08], dn_dK=-.003, dk_dK=.004)
    temp = np.array([[300., 305., 302.], [311., 310., 312.]])
    for t, result in zip(temp, _absorption(pump, temp)):
        np.testing.assert_allclose(result, pump_jacobian(**pump, temperature_K=t)[0], atol=1e-14, rtol=0.)
    fixed = dict(pump, thickness_nm=1e9, n=[1., 1e-8], dn_dK=0., dk_dK=0.)
    power = .1*pump_jacobian(**fixed, temperature_K=[300.])[0][0]
    bound = network_bound(thermal=thermal, pump=fixed, frequency_Hz=.2, bath_K=300.,
                          incident_W=.1, peak_W=0., power_W=np.full((5, 1), power),
                          subdivisions=1, support_cells=1, radius_K=.01)
    assert bound["status"] == "local" and bound["gain"] == 0. and bound["error_K"] < 1e-12
    with np.testing.assert_raises(ValueError):
        solve([[1.]])


if __name__ == "__main__":
    check()
