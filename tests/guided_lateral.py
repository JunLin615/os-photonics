"""Compare strip responses with a direct rectangular source calculation."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_lateral import strip_response, strip_opd, strip_bands
from os_photonics.guided_replay import replay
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
        q = np.zeros((2, 3, 2))
        q[:, 0, 1] = 1.
        path = strip_opd(thermal=thermal, length_m=length, frequency_Hz=1e5, modes=12,
                         power_W=q, **data["mechanics"])
        np.testing.assert_allclose(path[int(f > 0), 2], p["heat"], atol=1e-24, rtol=1e-12)
    power = np.array([[.01, .02], [.002j, .003]])
    common = dict(thermal=thermal, frequency_Hz=1e5, bath_K=300., coating=data["coating"])
    ref = replay(**common, power_W=power, **data["mechanics"], subdivisions=2, phases=64)
    orders = [1, -1, 2, -2]
    v = strip_bands(**common, length_m=length, modes=12, power_W=np.repeat(power[:, None, :]/3, 3, axis=1),
                    mechanics=data["mechanics"], samples=64, orders=orders)
    field = np.fft.fft(ref["field"], norm="forward")[orders]
    np.testing.assert_allclose(v["total"], np.repeat(field[:, None], 3, axis=1), atol=1e-14, rtol=0.)
    with np.testing.assert_raises(ValueError):
        strip_response(**dict(shape, modes=-1))


if __name__ == "__main__":
    check()
