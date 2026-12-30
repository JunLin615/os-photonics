"""Direct depth propagation with a forced thermal state, plus the DC parabola."""
import numpy as np
from scipy.linalg import expm
from os_photonics.guided_range import film_range


def check():
    cap = dict(thickness_m=120e-9, conductivity_W_mK=1.5, capacity_J_m3K=1.7e6, contact_m2K_W=1e-7)
    thermal = dict(area_m2=1e-8, height_m=1e-4, conductivity_W_mK=100., capacity_J_m3K=1e6, cap=cap, count=2)
    p = np.array([[.01, .01], [.002j, .001], [.001, -.001j]])
    args = dict(thermal=thermal, power_W=p, frequency_Hz=5e4, bath_K=300., valid_K=[300., 310.],
                subdivisions=3, phases=16)
    r = film_range(**args)
    assert r["status"] == "inside"
    d = cap["thickness_m"]
    dc = .02/1e-8*(1.1e-6+(d*d-r["depth_m"]**2)/(2*d*1.5))
    np.testing.assert_allclose(dc, r["rise_K"][0], rtol=1e-12)
    fine = [.02/1e-8*(1.1e-6+d*(1-np.linspace(0, 1, 61)**2)/3)]
    for m in (1, 2):
        iw = 2j*np.pi*m*5e4
        b = np.sqrt(iw*1e6/100.)
        impedance = np.tanh(b*1e-4)/(100*b)+1e-7

        def propagate(top):
            state = np.array([top, 0., 1.], complex)
            temps = [top]
            for power in p[m]:
                step = expm(np.array([[0., -1/1.5, 0.], [-iw*1.7e6, 0., power*2/(1e-8*d)],
                                      [0., 0., 0.]])*d/60)
                for _ in range(30):
                    state = step @ state
                    temps.append(state[0])
            return state[0]-state[1]*impedance, temps
        offset = propagate(0.)[0]
        _, ref = propagate(-offset/(propagate(1.)[0]-offset))
        np.testing.assert_allclose(r["rise_K"][m], ref[::10], atol=1e-12)
        fine.append(ref)
    t = 300.+np.fft.irfft(fine, n=1001, axis=0, norm="forward")
    assert r["interval_K"][0] <= t.min() <= t.max() <= r["interval_K"][1]
    assert film_range(**dict(args, valid_K=[300., 301.]))["status"] == "outside"
    assert film_range(**dict(args, valid_K=[300., r["sampled_K"][1]]))["status"] == "unresolved"
    for bad in (dict(power_W=p*1j), dict(phases=4), dict(subdivisions=0)):
        with np.testing.assert_raises(ValueError):
            film_range(**dict(args, **bad))


if __name__ == "__main__":
    check()
