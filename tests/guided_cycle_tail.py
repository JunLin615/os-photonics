"""Two oscillating sheet sources against the joint Fourier-moment bound."""
import numpy as np
from os_photonics.guided_cap import cap_response
from os_photonics.guided_cycle import example
from os_photonics.guided_moment_cycle import cycle_tail
from os_photonics.guided_moment_transfer import moment_response


def check():
    thermal = dict(example()["thermal"], count=2)
    cap = thermal["cap"]
    m = np.arange(65)
    settings = dict(thermal=thermal, length_m=1e-4, frequency_Hz=1e5, edges=[0., .25, 1.], modes=64)
    centers = np.array([.125, .625])
    drive = np.cos(np.outer(m, np.pi*centers))*np.sinc(np.outer(m, [.125, .375]))
    drive[1:] *= 2
    q = np.array([[.03, .04], [.012j, -.009]])
    y = [-.4, .47]
    moments = np.zeros((2, 2, 2, 3), complex)
    for i in range(2):
        moments[:, i, i] = q[:, i, None]*y[i]**np.arange(3)
    bound = cycle_tail(**settings, moments_W=moments)
    for j in (0, 1):
        freq = 1e5*j
        source = (drive @ moments[j].reshape(2, -1)).reshape(len(m), 2, 3)
        v = moment_response(thermal=thermal, length_m=1e-4, modes=m.tolist(),
                            frequency_Hz=freq, moments_W=source)
        lateral = (np.pi*m/1e-4)**2
        omega = 2*np.pi*freq
        a = 1e-4*np.sqrt(lateral+1j*omega*1e6/100.)
        exact = np.zeros((3, len(m)), complex)
        for i in (0, 1):
            r = cap_response(**cap, support_argument=a, support_resistance=1e-6, lateral_per_m2=lateral,
                             omega=omega, slices=2, source_depth_m=cap["thickness_m"]*(i+.5+y[i])/2)
            exact[:2] += np.array(list(r["slices_m2K_W"]))*drive[:, i]*q[j, i]/1e-8
            exact[2] += r["flux_ratio"]*drive[:, i]*q[j, i]
        assert np.all(abs(v["temperature_K"].T-exact[:2]) <= bound["temperature_K"][j]+1e-12)
        assert np.all(abs(v["support_W"]-exact[2]) <= bound["support_W"][j]+1e-15)
    moments[1, 0, 0, 0] = .04
    with np.testing.assert_raises(ValueError):
        cycle_tail(**settings, moments_W=moments)


if __name__ == "__main__":
    check()
