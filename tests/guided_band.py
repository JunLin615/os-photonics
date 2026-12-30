"""Independent axial quadrature and static pressure modal tail."""
import numpy as np
from scipy.special import polygamma
from os_photonics.guided_band import continuous_band


def check():
    mats = dict(size_m=[1., 1., 1.], conductivity_W_mK=2., capacity_J_m3K=3.,
                E_Pa=4., nu=0., alpha_per_K=.01, density_kg_m3=2., mass_per_s=.2)
    t, w = np.polynomial.legendre.leggauss(64)
    t, w = (t+1)/2, w/2
    modes = [(0, 0, 0), (0, 0, 2), (2, 0, 1), (1, 3, 4)]
    for f in (0., 1., 8.):
        row = continuous_band(**mats, frequency_Hz=f, modes=modes, power_W=[2.]*4,
                              force_N=[1.]*4, readout=[.3]*4)
        for j, (i, l, k) in enumerate(modes):
            a = np.sqrt(np.pi**2*(i*i+l*l)+3j*np.pi*f)
            b = (k+.5)*np.pi
            profile = np.sinh(a*(1-t))/(a*np.cosh(a)) if a else 1-t
            load = -.04*b*(w @ (profile*np.sin(b*t)))
            np.testing.assert_allclose(row["thermal_load_N"][j], load, rtol=1e-12)
    n = 100
    row = continuous_band(**mats, frequency_Hz=0., modes=[(0, 0, k) for k in range(n)],
                          power_W=[0.]*n, force_N=[1.]*n, readout=[1.]*n)
    tail = polygamma(1, n+.5)/np.pi**2
    np.testing.assert_allclose(row["sum_m"][1]+tail, .5, rtol=1e-13)


if __name__ == "__main__":
    check()
