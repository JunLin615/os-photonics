"""Batched moments and uniform-depth limit of the strip feedback."""
import numpy as np
from os_photonics.guided_moment_cycle import moment_cycle, _profile
from os_photonics.guided_lateral import lateral_cycle, modal_bands, strip_bands
from os_photonics.guided_absorption_shape import absorption_shape
from os_photonics.guided_cycle import example


def check():
    data = example()
    pump = data["pump"]
    t = np.array([[301., 302., 303.], [304., 305., 306.]])
    shapes = _profile(pump, t, 8)
    for i, temp in enumerate(t):
        ref = absorption_shape(pump=pump, temperature_K=temp, radius_K=0., depths=[.5], degree=8)
        np.testing.assert_allclose(shapes[i], ref["moments"], atol=1e-14, rtol=0.)
    spec = dict(thermal=dict(data["thermal"], count=3), length_m=1e-4, modes=16, frequency_Hz=1e4,
                edges=[0., .2, 1.], pump=pump, incident_W=[.03, .06], peak_W=[.005, -.01],
                bath_K=300., steps=100, tolerance_K=1e-10, phases=32, order=6)
    uniform = moment_cycle(**spec, degree=None)
    ref = lateral_cycle(**spec)
    np.testing.assert_allclose(uniform["cosine_K"], ref["cosine_K"], atol=1e-13, rtol=0.)
    read = {k: spec[k] for k in ("thermal", "length_m", "frequency_Hz", "bath_K")}
    read.update(coating=data["coating"], mechanics=data["mechanics"], samples=32,
                orders=[1, -1, 2, -2], midpoints=64)
    bands = modal_bands(**read, cosine_K=uniform["cosine_K"], support_W=uniform["support_W"])
    direct = strip_bands(**read, modes=16, edges=spec["edges"], power_W=ref["power_W"])
    for name in ("total", "change", "common_total", "opd_m"):
        np.testing.assert_allclose(bands[name], direct[name], atol=1e-14, rtol=0.)
    with np.testing.assert_raises(ValueError):
        modal_bands(**read, cosine_K=uniform["cosine_K"], support_W=uniform["support_W"][:, :-1])
    row = moment_cycle(**spec, degree=8)
    assert abs(row["cosine_K"]-ref["cosine_K"]).max() > 1e-6
    np.testing.assert_allclose(row["support_W"][0, 0], row["moments_W"][0, :, :, 0].sum(),
                               atol=1e-14, rtol=0.)
    with np.testing.assert_raises(ValueError):
        moment_cycle(**spec, degree=-1)


if __name__ == "__main__":
    check()
