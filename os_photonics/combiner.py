"""Two-mode coherent detector tolerances. Requires NumPy."""
from math import cos, sin, hypot, pi, isfinite
import numpy as np


def allowance(*, scattering, analyzer, angle_rad):
    """Bound |v S a|² changes for unit input and a cap around a unit ROW v.

    The physical ray distance is acos(abs(v @ v0.conj())). The result
    applies to mixed input states as well. All limits are dimensionless.
    """
    matrix = np.asarray(scattering, complex)
    row = np.asarray(analyzer, complex)
    if (matrix.shape != (2, 2) or row.shape != (2,)
            or not np.isfinite(matrix).all() or not abs(np.linalg.norm(row)-1) <= 1e-12
            or isinstance(angle_rad, bool) or not 0 <= angle_rad <= pi/2):
        raise ValueError("expected finite 2x2 S, normalized row, angular radius in [0, pi/2]")
    row = row/np.linalg.norm(row)
    orthogonal = np.array([-row[1].conjugate(), row[0].conjugate()])
    p, q = row@matrix, orthogonal@matrix
    # Half trace can attain +/- the signed diagonal difference plus
    # the cross term in magnitude. The determinant is phase independent.
    delta = float((np.vdot(q, q)-np.vdot(p, p)).real/2)
    overlap = np.vdot(p, q)
    a, b = abs(delta), abs(overlap)
    det = abs(np.linalg.det(matrix))
    norm2 = float(np.linalg.norm(matrix, 2)**2)
    if not all(map(isfinite, (a, b, det, norm2))):
        raise ArithmeticError("unresolved response scale")

    def radius(t):
        s, c = sin(t), cos(t)
        u = s*(a*s+b*c)
        return u+hypot(u, det*s)

    # At an interior stationary point, (b*(tan t-cot t)-2a)*radius
    # crosses det² from below. The bracketed factor increases strictly
    # when b>0. At any root radius'=0, hence there is at most one.
    low, high = 0., angle_rad
    if b > 0:
        for _ in range(58):
            t = (low+high)/2
            s, c = sin(t), cos(t)
            if (b*(s*s-c*c)-2*a*s*c)*radius(t) > det**2*s*c:
                high = t
            else:
                low = t
    else:
        low = high
    phase = (overlap.conjugate()/b if b else 1)*(1 if delta >= 0 else -1)
    t = (low+high)/2
    worst = row*cos(t)+orthogonal*(phase*sin(t))
    generic = norm2*sin(angle_rad)
    # Projector distance is sin of ray angle. Lipschitz remainder plus
    # numerical guard, not a directed-rounding certificate.
    guard = 64*np.finfo(float).eps*generic
    upper = min(generic, radius(t)+norm2*(high-low))+guard
    return dict(error=float(upper), generic=float(generic+guard), attained=float(radius(t)),
                angle_rad=float(t), row=worst)
