"""Pure-state extrema of a spatial readout at fixed mean absorbed power."""
import numpy as np
from .port_state import coefficients


def extremes(*, local_heat, kernel):
    """Evaluate a real kernel on points in nm and hold heat at half trace.

    Kernel values are per absorbed watt. Returned values are per incident
    watt. Pure input columns give the lower and upper values respectively.
    """
    points = np.asarray(local_heat["points_nm"])
    gram = np.asarray(local_heat["fraction"], complex)
    if (points.ndim != 2 or points.shape[1] != 3 or not len(points)
            or not np.isrealobj(points) or not np.isfinite(points).all()
            or gram.shape != (len(points), 2, 2) or not np.isfinite(gram).all()):
        raise ValueError("expected finite sample positions and two-port heat matrices")
    scale = np.max(abs(gram), axis=(1, 2))
    adjoint = gram.conj().transpose(0, 2, 1)
    if np.any(np.max(abs(gram-adjoint), axis=(1, 2)) > 1e-12*scale):
        raise ValueError("non-Hermitian heat")
    gram = (gram+adjoint)/2
    if np.any(np.linalg.eigvalsh(gram)[:, 0] < -1e-12*scale):
        raise ValueError("negative local heat")
    weights = np.asarray(kernel(points))
    if weights.shape != (len(points),) or not np.isrealobj(weights) or not np.isfinite(weights).all():
        raise ValueError("supply a finite real readout per sample")
    heat = gram.sum(axis=0)
    observable = np.einsum("i,ijk->jk", weights, gram)
    center, *axis = coefficients(heat)
    mean, *direction = coefficients(observable)
    axis, direction = np.array(axis), np.array(direction)
    length = np.linalg.norm(axis)
    if length:
        axis /= length
        direction -= (axis@direction)*axis
    radius = np.linalg.norm(direction)
    if radius <= 1e-13*np.linalg.norm(observable) or radius == 0:
        # A constant readout on the section admits any orthogonal pair.
        direction = np.eye(3)[np.argmin(abs(axis))]
    direction -= (axis@direction)*axis
    x, y, z = direction/np.linalg.norm(direction)
    _, states = np.linalg.eigh([[x, y-1j*z], [y+1j*z, -x]])
    return dict(absorption=heat, observable=observable, heat_fraction=center,
                interval=np.array([mean-radius, mean+radius]), states=states,
                heat_anisotropy=length)
