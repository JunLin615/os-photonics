"""Independent integration of signed triangular traces and analytic rectangle control."""
import numpy as np
from os_photonics.guided_trace import trace_modes, trace_budget


def check():
    nodes = np.array([[0., 0.], [.8, 0.], [.8, .7], [0., .7], [.41, .51]])
    faces = np.array([[0, 1, 4], [2, 1, 4], [3, 4, 2], [0, 4, 3]])
    loads = np.arange(15).reshape(5, 3)-5
    x, w = np.polynomial.legendre.leggauss(42)
    u, v = np.meshgrid((1+x)/2, (1+x)/2)
    basis = np.stack([1-u, u*(1-v), u*v], axis=-1).reshape(-1, 3)
    weight = (u*np.outer(w, w)/4).ravel()
    for lumped in (True, False):
        row = trace_modes(size_m=[1., 1.], xy_m=nodes, triangles=faces, nodal=loads,
                          orders=[11, 8], lumped=lumped)
        exact = np.zeros((12, 9, 3))
        for face in faces:
            p = nodes[face]
            xy = basis @ p
            q = basis @ row["density"][face]
            area = abs(np.linalg.det(p[1:]-p[:1]))
            a = np.cos(np.pi*np.outer(np.arange(12), xy[:, 0]))
            b = np.cos(np.pi*np.outer(xy[:, 1], np.arange(9)))
            for j in range(3):
                exact[:, :, j] += (a*(area*q[:, j]*weight)) @ b
        np.testing.assert_allclose(row["moments"], exact, atol=1e-12)
        np.testing.assert_allclose(row["moments"][0, 0], loads.sum(axis=0), atol=1e-12)
        if not lumped:
            np.testing.assert_allclose(row["residual"], 0., atol=1e-13)


def paths():
    p = [[0., .5], [0., .5]]
    q = [[.5, 1.], [.5, 1.]]
    x = np.arange(11)
    left = np.sinc(x/2)
    right = left*(-1.)**x
    beam = np.outer(left, left)
    contrast = beam-np.outer(right, right)
    moments = np.stack([2*beam, 3*beam, contrast], axis=-1)
    args = dict(size_m=[1.]*3, pump_m=p, positive_m=p, negative_m=q, frequency_Hz=.4,
                conductivity_W_mK=1., capacity_J_m3K=1., E_Pa=1., nu=.2, alpha_per_K=.02,
                density_kg_m3=1., mass_per_s=.1, heat_W=2., force_N=3., discrete_m=[0., 0.])
    a = trace_budget(**args, moments=moments)
    b = trace_budget(**args, moments=0*moments)
    for key in ("pump", "readout", "mixed"):
        np.testing.assert_allclose(a[key], 0., atol=1e-13)
        np.testing.assert_allclose(b[key], (1 if key == "mixed" else -1)*a["reference"], atol=1e-13)
    np.testing.assert_allclose(b["residual"], 0., atol=1e-13)


if __name__ == "__main__":
    check()
    paths()
