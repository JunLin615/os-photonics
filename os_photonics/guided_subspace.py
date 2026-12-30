"""Align modal groups to shared physical landmarks across nonmatching meshes."""


def alignment(basis, mass, landmarks):
    """Map an M-orthonormal eigenbasis to symmetric-whitened landmarks."""
    import numpy as np

    gram = landmarks.T @ (mass @ landmarks)
    w, v = np.linalg.eigh(gram)
    if w[0] <= 1e-12*w[-1]:
        raise ValueError("rank-deficient or poorly scaled landmarks")
    whitened = landmarks @ ((v/np.sqrt(w)) @ v.T)
    u, cosines, vh = np.linalg.svd(basis.T @ (mass @ whitened))
    if cosines[-1] <= 1e-10:
        raise ValueError("landmarks do not identify the entire selected subspace")
    return u @ vh, cosines


def _parts(item):
    import numpy as np

    drive, total = item
    readout = np.asarray(drive["readout_per_sqrt_kg"], float)
    matrix, load = (np.asarray(drive[k], float) for k in ("matrix_per_s2", "load_N_per_sqrt_kg"))
    n = readout.size
    total = np.asarray(total, complex)
    if (not n or readout.shape != (n,) or matrix.shape != (2, n, n)
            or load.shape != (2, n, 2) or total.shape != (2,)
            or not all(np.isfinite(x).all() for x in (readout, matrix, load, total))):
        raise ValueError("invalid drive shapes or nonfinite modal data")
    matrix = matrix[0]+1j*matrix[1]
    load = load[0]+1j*load[1]
    background = total-readout @ np.linalg.solve(matrix, load)
    return total, background, readout, matrix, load


def refine_subspace(*, fine, coarse_xy, coarse_z, coarse_both):
    """Extrapolate aligned mechanical operators and recombine heat and force paths.

    Each input is (band drive result, pair of complete complex heat and
    pressure paths in m). Keep loads, probes, frequency, ordered landmarks
    and physical subspace fixed. Coarse spacings are doubled as indicated.
    """
    import numpy as np

    meshes = [_parts(obj) for obj in (fine, coarse_xy, coarse_z, coarse_both)]
    if len({len(parts[2]) for parts in meshes}) != 1:
        raise ValueError("inconsistent band sizes")
    direct, background, readout, matrix, load = (
        (16*f-4*x-4*z+b)/9 for f, x, z, b in zip(*meshes))
    projected = background+readout @ np.linalg.solve(matrix, load)
    if not all(np.isfinite(x).all() for x in (direct, background, projected)):
        raise ValueError("nonfinite extrapolation")
    return dict(direct=direct.tolist(), projected=projected.tolist(), background=background.tolist())
