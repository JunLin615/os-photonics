"""Construct and check sampled frequency-dependent passive completions."""
import numpy as np


def check(*, frequency_Hz, incident, outgoing, matrices, slope_per_Hz, tolerance):
    """Verify calibrated columns, ordered by strictly increasing frequency."""
    x, y, s = (np.asarray(v, complex) for v in (incident, outgoing, matrices))
    f = np.asarray(frequency_Hz, float)
    if (x.ndim != 2 or x.shape != y.shape or x.shape[0] < 1 or x.shape[1] < 2
            or s.shape != (x.shape[1], x.shape[0], x.shape[0]) or f.shape != (x.shape[1],)
            or not all(np.isfinite(v).all() for v in (x, y, s, f))
            or np.any(f <= 0) or np.any(np.diff(f) <= 0)
            or not 0 <= slope_per_Hz < np.inf or not 0 <= tolerance < np.inf):
        raise ValueError("invalid calibrated frequencies, waves, matrices or bounds")
    residual = np.linalg.norm(np.einsum("ijk,ki->ij", s, x)-y.T, axis=1)
    norms = np.linalg.norm(s, 2, axis=(1, 2))
    slopes = np.linalg.norm(np.diff(s, axis=0), 2, axis=(1, 2))/np.diff(f)
    if not all(np.isfinite(v).all() for v in (residual, norms, slopes)):
        raise ArithmeticError("unresolved completion")
    valid = residual.max() <= tolerance and norms.max() <= 1 and slopes.max() <= slope_per_Hz
    return dict(status="witness" if valid else "unresolved", residual=residual,
                norms=norms, slopes_per_Hz=slopes)


def radial(*, incident, outgoing, input_radius, output_radius, fraction):
    """Try lengthening incident vectors and shortening outgoing ones."""
    x, y = (np.asarray(v, complex) for v in (incident, outgoing))
    a, b = (np.asarray(v, float) for v in (input_radius, output_radius))
    if (x.ndim != 2 or x.shape != y.shape or min(x.shape) < 1
            or not 0 <= fraction <= 1 or a.shape != b.shape or a.shape != (x.shape[1],)
            or np.any(a < 0) or np.any(b < 0) or not all(np.isfinite(v).all() for v in (x, y, a, b))):
        raise ValueError("invalid column data")
    u, v = np.linalg.norm(x, axis=0), np.linalg.norm(y, axis=0)
    if np.any(u <= 0):
        raise ValueError("need nonzero incident columns")
    x = x*(1+fraction*a/u)
    y = y*np.maximum(0., 1-np.divide(fraction*b, v, out=np.zeros_like(v), where=v > 0))
    s = np.einsum("ji,ki->ijk", y, x.conj())/np.linalg.norm(x, axis=0)[:, None, None]**2
    if not all(np.isfinite(t).all() for t in (x, y, s)):
        raise ArithmeticError("unresolved rank-one map")
    return dict(incident=x, outgoing=y, matrices=s)
