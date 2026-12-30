"""Uniform strip cancellation, evanescent guard and rectangular-source comparison."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_patch import guided_patch
from os_photonics.guided_strip_tail import strip_tail


def check():
    data = example()
    thermal = dict(data["thermal"], count=1)
    shared = dict(**data["mechanics"], thermal=thermal, length_m=1e-4, frequency_Hz=1e5)
    q = np.ones((2, 4, 1))
    flat = strip_tail(**shared, power_W=q, modes=8)
    assert flat["cycle_K"] == flat["cycle_m"] == 0.
    q[:, 1:] = 0.
    assert strip_tail(**dict(shared, frequency_Hz=2e5), power_W=q, modes=0)["cycle_m"] is None
    bound = strip_tail(**shared, power_W=q, modes=8)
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
