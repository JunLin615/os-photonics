"""Compare optical disks and feedback bounds with independent scattering derivatives."""
from itertools import product
import numpy as np
from os_photonics.guided_feedback import pump_jacobian, thermal_matrix
from os_photonics.guided_residual import feedback_bound, _loss


def check():
    cap = dict(thickness_m=120e-9, conductivity_W_mK=1.5, capacity_J_m3K=1.7e6, contact_m2K_W=1e-7)
    thermal = dict(area_m2=1e-8, height_m=1e-4, conductivity_W_mK=100., capacity_J_m3K=1e6, cap=cap, count=3)
    pump = dict(reference_K=300., valid_K=[300., 320.], substrate_n=1.52, wavelength_nm=532.,
                thickness_nm=120., n=[2.1, .08], dn_dK=-.003, dk_dK=.004)
    center = np.array([[303., 304., 306.], [308., 309., 310.]])
    disks = _loss(pump, center, np.full_like(center, .2))
    integral = _loss(pump, center, np.full_like(center, .2), integral=True)
    for x, y in zip(disks, integral):
        np.testing.assert_allclose(x.v.c, y.v.c, atol=1e-14, rtol=0.)
        np.testing.assert_allclose(x.g.c, y.g.c, atol=1e-14, rtol=0.)
    for i, point in enumerate(center):
        for delta in product((-.2, 0., .2), repeat=3):
            a, j = pump_jacobian(**pump, temperature_K=point+delta)
            for k, loss in enumerate(integral):
                assert abs(a[k]-loss.v.c[i, 0]) <= loss.v.r[i, 0]
                assert np.all(abs(j[k]-loss.g.c[i]) <= loss.g.r[i])
            for k, disk in enumerate(disks):
                assert abs(a[k]-disk.v.c[i, 0]) <= disk.v.r[i, 0]
                assert np.all(abs(j[k]-disk.g.c[i]) <= disk.g.r[i])
                if not any(delta):
                    np.testing.assert_allclose(j[k], disk.g.c[i], atol=1e-14, rtol=0.)
                    assert abs(a[k]-disk.v.c[i, 0]) <= 1e-14

    p = np.array([[.005, .006, .007], [.0005j, .001, .002]])
    args = dict(thermal=thermal, power_W=p, frequency_Hz=5e4, bath_K=300., pump=pump,
                incident_W=.1, peak_W=.03, phases=32, radius_K=.01, subdivisions=2)
    r = feedback_bound(**args)
    assert r["status"] == "unresolved"
    spectral = feedback_bound(**dict(args, phases=1024, pump_strip=.1))
    assert spectral["status"] == "unresolved"
    dc, ac = [thermal_matrix(**thermal, frequency_Hz=f)[0] @ row for f, row in zip((0., 5e4), p)]
    for angle in np.arange(257)*2*np.pi/257:
        intensity = .1+.03*np.cos(angle)
        phase = 2*np.exp(1j*angle)
        temperature = 300.+(dc+ac*phase).real
        a, _ = pump_jacobian(**pump, temperature_K=temperature)
        _, j = pump_jacobian(**pump, temperature_K=temperature+[.01, -.01, .01])
        assert np.all(intensity*abs(j).sum(axis=1) <= r["row_sum_W_K"])
        for result in (r, spectral):
            assert np.all(abs(intensity*a-(p[0]+phase*p[1]).real) <= result["power_error_W"])
    frozen = dict(pump, dn_dK=0., dk_dK=0.)
    loss, _ = pump_jacobian(**frozen, temperature_K=np.full(3, 300.))
    exact = feedback_bound(**dict(args, pump=frozen, peak_W=0., power_W=[.1*loss]))
    assert exact["status"] == "local" and exact["gain"] == 0 and exact["error_K"] < 1e-12
    finite = feedback_bound(**dict(args, pump=frozen, phases=1024, pump_strip=.1,
                                   power_W=[.1*loss, .015*loss]))
    assert finite["status"] == "local" and finite["error_K"] < 1e-12
    with np.testing.assert_raises(ValueError):
        feedback_bound(**args, pump_strip=0.)
    assert feedback_bound(**dict(args, radius_K=4.))["status"] == "unresolved_range"


if __name__ == "__main__":
    check()
