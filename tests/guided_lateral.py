"""Compare strip responses with a direct rectangular source calculation."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_lateral import strip_response
from os_photonics.guided_patch import guided_patch
from os_photonics.guided_feedback import thermal_matrix


def check():
    data = example()
    thermal = dict(data["thermal"], count=2)
    length = 1e-4
    shape = dict(thermal=thermal, length_m=length, strips=3, modes=12, frequencies_Hz=[0., 1e5])
    grid = strip_response(**shape)
    np.testing.assert_allclose(grid, grid.transpose(0, 3, 4, 1, 2), atol=1e-13, rtol=0.)
    for f, response in zip(shape["frequencies_Hz"], grid):
        mean = thermal_matrix(**thermal, frequency_Hz=f)[0]
        np.testing.assert_allclose(response[0].mean(axis=1), mean, atol=1e-13, rtol=0.)
        p = guided_patch(**data["mechanics"], size_m=[length]*3, heat_W=1., force_N=0.,
                         frequency_Hz=f, orders=[12, 0], conductivity_W_mK=100., capacity_J_m3K=1e6,
                         thermal_cap=dict(thermal["cap"], slices=2, source_fractions=[0., 1.]),
                         pump_m=[[0., length/3], [0., length]], probe_m=[[2*length/3, length], [0., length]])
        np.testing.assert_allclose(response[2, :, 0, 1], p["coating_slices_K"], atol=1e-13, rtol=0.)
    with np.testing.assert_raises(ValueError):
        strip_response(**dict(shape, modes=-1))


if __name__ == "__main__":
    check()
