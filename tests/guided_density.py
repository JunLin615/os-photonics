"""A finite cosine input on a two-face mesh and peak prior controls."""
import numpy as np
from os_photonics.guided_patch import guided_patch
from os_photonics.guided_density import density_range


def check():
    xy = np.array([[0., 0.], [1., 0.], [1., 1.], [0., 1.]])
    faces = np.array([[0, 1, 2], [0, 3, 2]])
    data = dict(size_m=[1., 1., 1.], frequency_Hz=.8, conductivity_W_mK=2., capacity_J_m3K=3.,
                E_Pa=4., nu=.2, alpha_per_K=.02, density_kg_m3=2., mass_per_s=.1)
    left, right = [[0., .5], [0., 1.]], [[.5, 1.], [0., 1.]]
    args = dict(data, positive_m=left, negative_m=right, xy_m=xy, triangles=faces, force_N_W=.02)
    # Peak flux 1.5, mean one. The uniform mode drops out of the readout.
    t, w = np.polynomial.legendre.leggauss(20)
    u, v = np.meshgrid((t+1)/2, (t+1)/2)
    hats = np.stack([1-u, u*(1-v), u*v], axis=-1).reshape(-1, 3)
    b = np.zeros(4)
    for face in faces:
        flux = 1+.5*np.cos(np.pi*(hats @ xy[face])[:, 0])
        b[face] += (flux*(u*np.outer(w, w)/4).ravel()) @ hats
    def exact(probe):
        out = guided_patch(**data, probe_m=probe, pump_m=left, orders=[1, 0],
                           heat_W=float(np.pi/8), force_N=float(.02*np.pi/8))
        return np.array([out[k] for k in ("heat", "force", "joint")])
    ref = exact(left)-exact(right)
    for n in (2, 8, 16):
        r = density_range(**args, power_W=b, orders=[n, n], peak_W_m2=1.5)
        assert (abs(r["center_m"]-ref) <= r["radius_m"]).all()
    uniform = density_range(**args, power_W=np.array([2,1,2,1])/6, orders=[8,8], peak_W_m2=1.)
    np.testing.assert_allclose(uniform["center_m"], 0., atol=1e-14)
    assert max(uniform["radius_m"]) < 1e-8
    assert density_range(**args, power_W=b, orders=[0,0], peak_W_m2=1.5)["status"] == "unresolved"
    try:
        density_range(**args, power_W=b, orders=[8, 8], peak_W_m2=.9)
    except ValueError:
        pass
    else:
        raise AssertionError("impossible peak accepted")


if __name__ == "__main__":
    check()
