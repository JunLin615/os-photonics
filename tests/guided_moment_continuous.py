"""Time independent uniform limit and independent refined strip comparisons."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_moment_cycle import moment_cycle
from os_photonics.guided_moment_continuous import continuous_feedback, _density_bounds
from os_photonics.guided_absorption_shape import absorption_shape


def check():
    data = example()
    spec = dict(thermal=dict(data["thermal"], count=2), pump=data["pump"], length_m=1e-4,
                frequency_Hz=1e4, steps=100, tolerance_K=1e-11, degree=6, order=8, phases=32,
                modes=64, bath_K=300., edges=[0., .25, 1.], incident_W=[.02, .03], peak_W=[.002, -.003])
    test = continuous_feedback(**spec, expansion=256, radius_K=.01, strip=1.5)
    assert test["status"] == "local"
    corrected = continuous_feedback(**spec, expansion=512, radius_K=.01, strip=2.,
                                    corrections=1, depth_degree=8, return_center=True)
    assert corrected["status"] == "local"
    assert corrected["defects_K"][1] < corrected["defects_K"][0]/100
    assert test["residual_floor_K"] <= test["residual_K"]
    small = continuous_feedback(**spec, expansion=512, radius_K=1e-9, strip=2.)
    assert small["status"] == "excluded_radius", small
    t = moment_cycle(**spec)["temperature_rise_K"]
    fine = moment_cycle(**dict(spec, modes=512, order=16, phases=64, degree=8))["temperature_rise_K"]
    np.testing.assert_allclose(corrected["temperature_rise_K"], fine[:len(t)], atol=1e-7, rtol=0.)
    def sample(a):
        return np.fft.irfft(a, n=256, axis=0, norm="forward")
    assert 1e-8 < abs(sample(fine)-sample(t)).max() < test["error_K"]
    level, jumps = _density_bounds(spec, t, 0.)
    for j, temp in enumerate(sample(t)[::32]):
        light = (spec["incident_W"]+np.cos(2*np.pi*j/8)*np.array(spec["peak_W"]))/np.diff(spec["edges"])
        values = []
        for i, row in enumerate(temp):
            v = absorption_shape(pump=data["pump"], temperature_K=row+300., radius_K=0.,
                                 depths=np.linspace(0., 1., 65))
            values.append(light[i]*v["fractions"][:, None]*v["density"])
        assert np.all(np.maximum(*values) <= level[:, None])
        assert abs(values[0]-values[1]).max() <= jumps
    fixed = dict(spec, edges=[0., 1.], incident_W=[.04], peak_W=[0.],
                 pump=dict(data["pump"], dn_dK=0., dk_dK=0.))
    uniform = continuous_feedback(**fixed, expansion=64, radius_K=.001, strip=2.)
    assert uniform["status"] == "local" and uniform["gain"] == uniform["spatial_K"] == 0.


if __name__ == "__main__":
    check()
