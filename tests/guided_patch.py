"""Installed homogeneous slab checks without Physics or the FE examples."""
import numpy as np
from os_photonics.guided_patch import guided_patch, _transfer


def uniform():
    face = [[0, .2], [0, .3]]
    for nu in (-.4, 0, .3):
        result = guided_patch(size_m=[.2, .3, .1], pump_m=face, probe_m=face, heat_W=.4,
                              force_N=.6, conductivity_W_mK=2, capacity_J_m3K=3, E_Pa=5, nu=nu,
                              alpha_per_K=.001, density_kg_m3=10, mass_per_s=0, frequency_Hz=0,
                              orders=[0, 0])
        # Static constrained thermal strain integrated over a triangular profile.
        h = -.001*(1+nu)/(1-nu)*.4*.1**2/(2*.2*.3)
        f = 2*.1*.6*(1+nu)*(1-2*nu)/(5*(1-nu)*.2*.3)
        np.testing.assert_allclose(list(result.values()), [h, f, h+f], rtol=1e-12)


def overlaps():
    a = np.array([1e-6j, 1e-5, 5+2j, 4+5j, 4+3j, 5+0j])
    b = np.array([1+2j, 1j*1e-5, 5+2j, 4+2j, 6+2j, 0j])
    t, w = np.polynomial.legendre.leggauss(48)
    s = (1+t[:, None])/2
    numeric = (w/2) @ (np.sinh(a*s)*np.cosh(b*s)/(a*np.cosh(a)*np.cosh(b)))
    thermal, _ = _transfer(a, b)
    np.testing.assert_allclose(thermal, numeric, rtol=1e-11)
    # At high spatial orders the rear terms are exponentially negligible.
    x, y = np.array([1200.+0j]), np.array([950.+0j])
    with np.errstate(over="raise", invalid="raise"):
        thermal, pressure = _transfer(x, y)
    np.testing.assert_allclose(thermal, 1/(x*(x+y)), rtol=1e-12)
    np.testing.assert_allclose(pressure, 1/y, rtol=1e-12)


def samples():
    # The equal-weight midpoint average exactly eliminates all nonconstant
    # cosine modes below twice the number of sample positions along each axis.
    face = [[0, .2], [0, .3]]
    points = [[.2*(i+.5)/3, .3*(j+.5)/4] for j in range(4) for i in range(3)]
    args = dict(size_m=[.2, .3, .1], pump_m=[[0, .15], [.1, .2]], heat_W=.4, force_N=.6,
                conductivity_W_mK=2, capacity_J_m3K=3, E_Pa=5, nu=.2, alpha_per_K=.001,
                density_kg_m3=10, mass_per_s=.1, frequency_Hz=1., orders=[5, 7])
    mean = guided_patch(**args, probe_m=face)
    result = guided_patch(**args, sample_xy_m=points)
    for k in mean:
        np.testing.assert_allclose(np.mean(result[k]), mean[k], rtol=1e-12)
    for invalid in ({}, dict(probe_m=face, sample_xy_m=points), dict(sample_xy_m=[[0, .31]])):
        try:
            guided_patch(**args, **invalid)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid sample configuration")


if __name__ == "__main__":
    uniform()
    overlaps()
    samples()
