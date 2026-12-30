"""Real multiplier witnesses under an induced perturbation bound."""
from .film_loads import _finite


def growth(monodromy, error, *, margin, bracket):
    """Test contraction, growth and an optional real eigenvalue bracket.

    An error is an absolute spectral-norm radius for a real matrix.
    A bracket is an increasing pair of real shifts or None.
    """
    import numpy as np
    matrix = np.asarray(monodromy)
    if (matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1] or not matrix.size
            or matrix.dtype.kind not in "iuf" or not np.isfinite(matrix).all()
            or not _finite(error) or error < 0 or not _finite(margin) or not 0 < margin < 1):
        raise ValueError("need real finite matrix, nonnegative error and fractional margin")
    matrix = matrix.astype(float)

    def witness(shift):
        shifted = shift*np.eye(len(matrix))-matrix
        smallest = np.linalg.svd(shifted, compute_uv=False)[-1]
        sign = int(np.linalg.slogdet(shifted)[0]) if smallest > error else None
        return dict(shift=shift, smallest=float(smallest), sign=sign)

    threshold = witness(1.+margin)
    upper = float(np.linalg.norm(matrix, 2))+error
    status = "contraction" if upper < 1-margin else "unresolved"
    if threshold["sign"] == -1:
        status = "growth"
    result = dict(status=status, threshold=threshold, gain_upper=upper)
    if bracket is not None:
        lo, hi = bracket
        if not (_finite(lo) and _finite(hi) and lo < hi):
            raise ValueError("need increasing finite shifts")
        a, b = witness(lo), witness(hi)
        result.update(endpoints=[a, b], sign_change={a["sign"], b["sign"]} == {-1, 1})
    return result
