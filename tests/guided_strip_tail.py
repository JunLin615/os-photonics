"""Uniform strip cancellation, evanescent guard and rectangular-source comparison."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_patch import guided_patch
from os_photonics.guided_strip_tail import strip_tail, lateral_bound, strip_variation
from os_photonics.guided_residual import feedback_bound
from os_photonics.guided_feedback import pump_jacobian


def check():
    data = example()
    thermal = dict(data["thermal"], count=1)
    shared = dict(**data["mechanics"], thermal=thermal, length_m=1e-4, frequency_Hz=1e5)
    pump = dict(data["pump"], dn_dK=0., dk_dK=0.)
    absorption = pump_jacobian(**pump, temperature_K=[300.])[0]
    power = np.array([.1*absorption, .01*absorption])
    settings = dict(pump=pump, thermal=thermal, frequency_Hz=1e5, bath_K=300.,
                    phases=512, radius_K=.01, pump_strip=.1)
    uniform = feedback_bound(**settings, incident_W=.1, peak_W=.02,
                             power_W=power, subdivisions=2)
    strip = lateral_bound(**settings, incident_W=[.05]*2, peak_W=[.01]*2,
                          power_W=np.repeat(power[:, None, :]/2, 2, axis=1),
                          length_m=1e-4, modes=8, mechanics=data["mechanics"])
    assert uniform["status"] == strip["status"] == "local"
    assert strip["spatial_K"] == strip["gain"] == 0.
    np.testing.assert_allclose(strip["error_K"], uniform["error_K"], atol=1e-14, rtol=0.)
    spatial = dict(modes=32, subdivisions=8, phases=16)
    full = lateral_bound(**settings, incident_W=[.05]*2, peak_W=[.01]*2,
                         power_W=np.repeat(power[:, None, :]/2, 2, axis=1), continuous=spatial,
                         length_m=1e-4, modes=8, mechanics=data["mechanics"])
    assert full["status"] == "local" and full["continuity_floor_K"] < 1e-14
    assert full["spatial_K"] < 1e-14
    sharp = lateral_bound(**settings, incident_W=[.1, 0.], peak_W=[.02, 0.],
                          power_W=power[:, None, :]*np.array([1., 0.])[None, :, None], continuous=spatial,
                          length_m=1e-4, modes=8, mechanics=data["mechanics"])
    assert sharp["status"] == "excluded_radius" and sharp["continuity_floor_K"] > .01
    q = np.ones((2, 4, 1))
    flat = strip_tail(**shared, power_W=q, modes=8)
    assert flat["cycle_K"] == flat["cycle_m"] == 0.
    q[:, 1:] = 0.
    assert strip_tail(**dict(shared, frequency_Hz=2e5), power_W=q, modes=0)["cycle_m"] is None
    bound = strip_tail(**shared, power_W=q, modes=8)
    variation = strip_variation(thermal=thermal, length_m=1e-4, frequency_Hz=1e5, power_W=q[:1],
                                modes=128, mean_modes=8, mechanics=data["mechanics"], bath_K=300.,
                                subdivisions=32, phases=1)
    gap = 0.
    for i in range(4):
        points = [[float(x), 5e-5] for x in np.linspace(i*2.5e-5, (i+1)*2.5e-5, 97)]
        common = dict(**data["mechanics"], size_m=[1e-4]*3, heat_W=1., force_N=0.,
                      frequency_Hz=0., conductivity_W_mK=100., capacity_J_m3K=1e6,
                      thermal_cap=dict(thermal["cap"], slices=1, source_fractions=[1.]),
                      pump_m=[[0., 2.5e-5], [0., 1e-4]])
        ref = guided_patch(**common, orders=[2048, 0], sample_xy_m=points)
        mean = guided_patch(**common, orders=[8, 0], probe_m=[[i*2.5e-5, (i+1)*2.5e-5], [0., 1e-4]])
        t = np.array(ref["coating_mean_K"]).real
        gap = max(gap, abs(t-mean["coating_mean_K"]).max())
        lo, hi = variation["strip_K"][i]
        assert lo <= 300+t.min() and 300+t.max() <= hi
    assert variation["max_deviation_K"][0] <= gap <= variation["max_deviation_K"][1]
    for j, hz in enumerate((0., 1e5)):
        def solve(n):
            return guided_patch(**data["mechanics"], size_m=[1e-4]*3, heat_W=1., force_N=0.,
                                frequency_Hz=hz, orders=[n, 0], conductivity_W_mK=100., capacity_J_m3K=1e6,
                                thermal_cap=dict(thermal["cap"], slices=1, source_fractions=[1.]),
                                pump_m=[[0., 2.5e-5], [0., 1e-4]], probe_m=[[0., 2.5e-5], [0., 1e-4]])
        coarse, fine = solve(8), solve(4096)
        assert abs(coarse["heat"]-fine["heat"]) <= bound["opd_m"][j]
        assert abs(coarse["coating_mean_K"]-fine["coating_mean_K"]) <= bound["temperature_K"][j]


if __name__ == "__main__":
    check()
