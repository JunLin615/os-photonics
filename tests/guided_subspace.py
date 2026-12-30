"""Analytic rotation and extrapolation controls for modal groups."""
import numpy as np
from os_photonics.guided_subspace import alignment, refine_subspace


def sample(x, z, angle):
    c, s = np.cos(angle), np.sin(angle)
    q = np.array([[c, s], [-s, c]])
    basis = np.diag([1., .5])
    rotation, cosines = alignment(basis @ q, np.diag([1., 4.]), basis)
    np.testing.assert_allclose(cosines, 1., atol=1e-12)
    np.testing.assert_allclose(q @ rotation, np.eye(2), atol=1e-12)
    perturb = x*x+3*z*z+x*x*z*z
    eigenvalues = np.array([1j+perturb, 2+1j-perturb])
    readout = np.array([3., 2.+perturb])
    load = np.array([[1., 2j], [3j+perturb, 4.]])
    total = readout @ (load/eigenvalues[:, None])+perturb
    d = rotation.T @ q.T @ np.diag(eigenvalues) @ q @ rotation
    p = rotation.T @ q.T @ load
    return dict(matrix_per_s2=[d.real, d.imag], load_N_per_sqrt_kg=[p.real, p.imag],
                readout_per_sqrt_kg=readout @ q @ rotation), total


def control():
    result = refine_subspace(fine=sample(.5, .5, .9), coarse_xy=sample(1, .5, -1.4),
                             coarse_z=sample(.5, 1, 3.2), coarse_both=sample(1, 1, 1.7))
    np.testing.assert_allclose(result["projected"], sample(0, 0, 0)[1], atol=1e-12)
    for shape in (np.ones((3, 2)), np.eye(3)[:, 1:]):
        try:
            alignment(np.eye(3)[:, :2], np.eye(3), shape)
        except ValueError:
            pass
        else:
            raise AssertionError("unidentified basis accepted")


if __name__ == "__main__":
    control()
