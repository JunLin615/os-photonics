"""Signed thermal observations of point sources in a constant-conductivity box."""
import numpy as np


def project(*, points_m, power_W, origin_m, lengths_m, conductivity_W_mK, modes, shape=None):
    """Volume mean temperature rise times mixed cosine/sine test functions.

    Prescribe zero rise at z-min and zero flux on the other five faces.
    With shape, use the cell-centered finite-volume operator and centers.
    """
    p, power = np.asarray(points_m, float), np.asarray(power_W, float)
    origin, length = np.asarray(origin_m, float), np.asarray(lengths_m, float)
    indices = np.asarray(modes)
    if (p.shape != (power.size, 3) or power.ndim != 1 or not power.size
            or length.shape != (3,) or origin.shape != (3,) or indices.ndim != 2
            or indices.shape[1] != 3 or not len(indices) or indices.dtype.kind not in "iu"
            or not np.all(indices >= 0) or not np.all(length > 0) or np.any(power < 0)
            or not all(np.isfinite(v).all() for v in (p, power, origin, length))
            or not 0 < conductivity_W_mK < np.inf):
        raise ValueError("invalid source, thermal box or mode indices")
    x = p-origin
    if not np.all((x >= 0) & (x <= length)):
        raise ValueError("uncovered point source")
    wave = np.pi*(indices+[0, 0, .5])/length
    argument = x[:, None, :]*wave
    basis = np.cos(argument[:, :, :2]).prod(axis=2)*np.sin(argument[:, :, 2])
    if shape is not None:
        size = np.asarray(shape)
        if (size.shape != (3,) or size.dtype.kind not in "iu" or not np.all(size >= 2)
                or np.any(indices >= size)):
            raise ValueError("use resolved cell-centered modes")
        step = length/size
        cell = x/step-.5
        if not np.allclose(cell, np.rint(cell), rtol=0, atol=1e-9):
            raise ValueError("finite-volume powers must be at cell centers")
        wave = 2*np.sin(wave*step/2)/step
    eigenvalues = (wave**2).sum(axis=1)
    moments = power@basis
    temperatures = moments/(conductivity_W_mK*length.prod()*eigenvalues)
    if not (np.isfinite(temperatures).all() and np.isfinite(eigenvalues).all()):
        raise ArithmeticError("unresolved thermal modes")
    return dict(projection_K=temperatures, source_W=moments, eigenvalue_m2_inv=eigenvalues,
                basis=basis)
