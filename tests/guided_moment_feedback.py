"""Bound derivative sums and cyclic response to independent buried sheets."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_cap import cap_response
from os_photonics.guided_feedback import pump_jacobian
from os_photonics.guided_moment_feedback import _gain_kernel, _density_slope, moment_feedback


def check():
    data = example()
    pump = data["pump"]
    t = np.array([[301., 303.], [304., 302.]])
    slopes = _density_slope(pump, t, .01)
    for vector, bound in zip(t, slopes):
        _, jac = pump_jacobian(**pump, temperature_K=np.repeat(vector+[.01, -.01], 32))
        grad = jac.reshape(2, 32, 2, 32).sum(axis=3)
        assert np.all(abs(grad).sum(axis=(1, 2)) < bound)
    thermal = dict(data["thermal"], count=2)
    spec = dict(pump=pump, thermal=thermal, length_m=1e-4, frequency_Hz=1e5, phases=32, order=4,
                edges=[0., .25, 1.], modes=32, steps=100, tolerance_K=1e-10, bath_K=300.,
                incident_W=[.01, .03], peak_W=[.002, -.004], degree=4)
    kernel = _gain_kernel(spec)
    m = np.arange(33)
    lateral = (np.pi*m/1e-4)**2
    basis = np.cos(np.outer(np.pi*m, [.125, .625]))*np.sinc(np.outer(m, [.125, .375]))
    response = []
    for j in range(5):
        w = 2*np.pi*j*1e5
        a = 1e-4*np.sqrt(lateral+1j*w*1e6/100.)
        r = cap_response(**thermal["cap"], support_argument=a, support_resistance=1e-6,
                         omega=w, lateral_per_m2=lateral, slices=2,
                         source_depth_m=thermal["cap"]["thickness_m"]*.99)
        response.append(np.einsum("am,mi,mj,m->iaj", np.array(list(r["slices_m2K_W"])),
                                  basis, basis, 1.+(m != 0))/1e-8)
    sampled = np.fft.irfft(response, n=32, axis=0)
    assert np.all(abs(sampled).sum(axis=0) <= kernel[:, :, :, 1])
    v = moment_feedback(**spec, radius_K=1e-5)
    assert v["status"] == "local" and v["support_error_W"] < 1e-9
    assert moment_feedback(**spec, radius_K=20.)["status"] == "unresolved_range"


if __name__ == "__main__":
    check()
