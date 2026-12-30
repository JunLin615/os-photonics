"""Fit one signed vector harmonic on the outer half of a sphere."""
import numpy as np


def reconstruct(*, points_nm, volume_nm3, field, targets_nm, radius_nm, mode, degree):
    """Fit Cartesian samples in beam coordinates. Return Cartesian predictions."""
    p, q = (np.asarray(a, float)/radius_nm for a in (points_nm, targets_nm))
    v, f = np.asarray(volume_nm3, float), np.asarray(field, complex)
    if (not 0 < radius_nm < np.inf or type(mode) is not int or type(degree) is not int
            or not 0 <= degree <= 10 or p.ndim != 2 or p.shape[1] != 3 or f.shape != p.shape
            or q.ndim != 2 or q.shape[1] != 3 or v.shape != (len(p),) or not len(q)
            or not all(np.isfinite(x).all() for x in (p, q, v, f)) or not np.all(v > 0)):
        raise ValueError("invalid harmonic, polynomial degree or sample arrays")
    r, t = (np.linalg.norm(a, axis=1) for a in (p, q))
    if np.any(r > 1+1e-12) or np.any(t < .5-1e-12) or np.any(t > 1+1e-12):
        raise ValueError("expected sphere data and outer half-shell targets")
    use = r >= .5
    if not use.any():
        raise ArithmeticError("empty shell")
    weights = np.sqrt(v[use]/v[use].sum())
    # Columns are coefficients along e+, e-, z in an orthonormal basis.
    basis = np.array([[1, 1, 0], [-1j, 1j, 0], [0, 0, np.sqrt(2)]])/np.sqrt(2)
    values = f[use]@basis

    def matrix(points, radii, m):
        x, y, z = points.T
        phase = (x+1j*np.sign(m)*y)**abs(m)
        a, b = [np.polynomial.legendre.legvander(u, degree)
                for u in (4*radii-3, z/radii)]
        return np.column_stack([phase*a[:, i]*b[:, j] for i in range(degree+1)
                                for j in range(degree+1-i)])

    result, condition, residual = [], [], []
    for m, column in zip((mode-1, mode+1, mode), values.T):
        design = matrix(p[use], r[use], m)*weights[:, None]
        target = weights*column
        coeff, _, rank, singular = np.linalg.lstsq(design, target, rcond=None)
        if rank < design.shape[1] or singular[0] > 1e8*singular[-1]:
            raise ArithmeticError("unresolved shell fit")
        condition.append(float(singular[0]/singular[-1]))
        residual.append(float(np.linalg.norm(design@coeff-target)))
        result.append(matrix(q, t, m)@coeff)
    return dict(field=np.column_stack(result)@basis.conj().T, condition=condition,
                residual=residual)
