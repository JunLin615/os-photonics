"""Signed decomposition of a complex field discrepancy on a weighted grid."""
import numpy as np


def decompose(*, reference, weights, direct, reverse, first, second, both, integrated):
    """Split direct minus reference using a two-factor substitution experiment.

    Each field has shape (directions, components). first and second replace
    just the named factor in reverse. Half the interaction goes to each.
    """
    ref = np.asarray(reference, complex)
    w = np.asarray(weights, float)
    fields = [np.asarray(a, complex) for a in (direct, reverse, first, second, both, integrated)]
    if (ref.ndim != 2 or w.shape != (len(ref),) or np.any(w < 0)
            or any(f.shape != ref.shape for f in fields)
            or not all(np.isfinite(f).all() for f in [ref, w]+fields)):
        raise ValueError("expected matching finite fields and nonnegative direction weights")
    d, r, a, b, ab, s = fields
    interaction = (r-a)-(b-ab)
    terms = np.stack([d-r, ((r-a)+(b-ab))/2, ((r-b)+(a-ab))/2, ab-s, s-ref])

    def norm(x):
        return np.linalg.norm(x*np.sqrt(w[:, None]))

    scale = norm(ref)
    if not 0 < scale < np.inf:
        raise ValueError("reference must have finite positive weighted norm")
    total = d-ref
    normalized = (terms*np.sqrt(w[:, None])/scale).reshape(len(terms), -1)
    gram = normalized.conj()@normalized.T
    projection = normalized.conj()@(total*np.sqrt(w[:, None])/scale).ravel()
    errors = np.linalg.norm(normalized, axis=1)
    residual = norm(total)/scale
    if not np.isfinite(gram).all() or not np.isfinite(projection).all():
        raise ArithmeticError("unresolved normalized field products")
    return dict(labels=["readout", "first", "second", "quadrature", "boundary"],
                relative=errors.tolist(), total=float(residual),
                gram_real=gram.real.tolist(), gram_imag=gram.imag.tolist(),
                signed_squared=projection.real.tolist(),
                interaction=float(norm(interaction)/scale),
                closure=float(norm(terms.sum(axis=0)-total)/scale),
                cancellation=None if not errors.sum() else float(1-residual/errors.sum()))
