"""Subtriangle support, nodal action and oscillatory quadrature."""
import numpy as np
from os_photonics.guided_positive import positive_moments, positive_trace


def check():
    xy = np.array([[0., 0.], [1., 0.], [1., 1.], [0., 1.]])
    spec = dict(size_m=[1., 1.], xy_m=xy, triangles=[[0, 1, 2], [0, 3, 2]])
    for fraction in (1., .5, 1e-6):
        b = [.1, .2, .7, 0.]
        r = positive_trace(**spec, nodal=b, fraction=fraction)
        assert r["face_indices"].tolist() == [0]
        cells = r["cells_m"]
        assert np.all(cells >= -1e-15) and np.all(cells <= 1.+1e-15)
        assert np.all(cells[:, :, 1] <= cells[:, :, 0]+1e-15)
        np.testing.assert_allclose(r["total"] @ cells.mean(axis=1), b @ xy)
        m = positive_moments(size_m=[1., 1.], cells_m=cells, total=r["total"], orders=[12, 11])
        z, w = np.polynomial.legendre.leggauss(40)
        u, v = np.meshgrid((1+z)/2, (1+z)/2)
        basis = np.stack([1-u, u*(1-v), u*v], axis=-1).reshape(-1, 3)
        x, y = (basis @ cells[0]).T
        weights = (u*np.outer(w, w)/2).ravel()
        ref = (np.cos(np.pi*np.outer(np.arange(13), x))*weights) @ np.cos(np.pi*np.outer(y, np.arange(12)))
        np.testing.assert_allclose(m, ref, atol=1e-12, rtol=1e-12)
    try:
        positive_trace(**spec, nodal=[1., 0., 0., 0.])
    except ValueError:
        pass
    else:
        raise AssertionError("isolated source represented by area density")


if __name__ == "__main__":
    check()
