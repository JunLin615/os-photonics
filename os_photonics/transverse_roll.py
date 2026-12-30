"""Demodulate transverse force for a rotating sample under fixed illumination."""
import numpy as np


def _basis(roll_deg):
    angles = np.asarray(roll_deg, dtype=float)
    if angles.ndim != 1 or not np.isfinite(angles).all():
        raise ValueError("expected finite roll angles")
    phase = np.exp(1j*np.deg2rad(angles % 360))
    return np.column_stack((np.ones_like(phase), phase, phase.conj()))


def fit(*, roll_deg, force_xy_N, error_xy_N, predict_deg=()):
    """Fit constant and ±1 angular harmonics of Fx+i Fy by least squares.

    Bounds propagate independent symmetric per-axis errors for fixed angles.
    They exclude model discrepancy and angle errors. Use the same lab axes
    for every frame and positive right-handed sample rotations about +z.
    """
    B = _basis(roll_deg)
    F = np.asarray(force_xy_N, float)
    error = np.asarray(error_xy_N, float)
    if (F.shape != (len(B), 2) or error.shape != F.shape or len(B) < 3
            or not np.isfinite(F).all() or not np.isfinite(error).all() or np.any(error < 0)):
        raise ValueError("use at least three finite force pairs and nonnegative error pairs")
    U, singular, Vh = np.linalg.svd(B, full_matrices=False)
    if singular[-1] <= singular[0]*max(B.shape)*np.finfo(float).eps:
        raise ValueError("constant and ±1 roll terms are not identifiable")
    inverse = (Vh.conj().T/singular)@U.conj().T

    def propagate(matrix):
        z = matrix@(F[:, 0]+1j*F[:, 1])
        result = np.column_stack((z.real, z.imag))
        # Sum the support functions of the independent input boxes.
        radius = abs(matrix.real)@error+abs(matrix.imag)@error[:, ::-1]
        if not np.isfinite(result).all() or not np.isfinite(radius).all():
            raise ArithmeticError("nonfinite force reconstruction")
        return result, radius

    components, bounds = propagate(inverse)
    predicted, widths = propagate(_basis(predict_deg)@inverse)
    return dict(orders=[0, 1, -1], coefficients_N=components, coefficient_error_N=bounds,
                residual_N=F-propagate(B@inverse)[0], condition=float(singular[0]/singular[-1]),
                predicted_N=predicted, prediction_error_N=widths)
