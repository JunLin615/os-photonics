"""Complex angular index perturbations on a half-radius homogeneous core."""
from math import isfinite, radians
import numpy as np
from .graded_sidebands import derivative


def _terms(terms):
    result = []
    for j, angle, amplitude in terms:
        if (type(j) is not int or not 1 <= j <= 32
                or type(angle) not in (int, float) or not isfinite(angle)
                or not isfinite(abs(amplitude))):
            raise ValueError("expected (positive order <=32, degrees, complex weight)")
        result.append((j, radians(angle), complex(amplitude)))
    if not result:
        raise ValueError("empty angular profile")
    return result


def ramp(r):
    return np.maximum(0, 2*r-1)


def perturbation(points, terms):
    """Return dn/dd at Cartesian points divided by the sphere radius."""
    p = np.asarray(points)
    if (p.ndim < 1 or p.shape[-1] != 3 or not np.isrealobj(p)
            or not np.isfinite(p).all() or np.any(np.linalg.norm(p, axis=-1) > 1+1e-12)):
        raise ValueError("expected finite points inside unit ball")
    xy = p[..., 0]+1j*p[..., 1]
    return ramp(np.linalg.norm(p, axis=-1))*sum(
        c*(xy**j*np.exp(-1j*j*a)).real for j, a, c in _terms(terms))


def superpose(m, slope, spin, terms):
    """Weight the two signed components of each reciprocal derivative.

    Input modes and complex fields follow graded_sidebands.derivative.
    Return one array per term and their coherent sum, in the original
    signed mode order. The second field axis indexes modes.
    """
    m = np.asarray(m)
    slope = np.asarray(slope, complex)
    if (m.ndim != 1 or m.dtype.kind not in "iu" or len(m) != len(np.unique(m))
            or spin not in (-1, 1) or slope.ndim != 3 or slope.shape[1:] != (len(m), 2)
            or not np.isfinite(slope).all()):
        raise ValueError("expected distinct modes and finite two-component fields")
    offset = m.astype(int)-spin
    parts = []
    for j, angle, weight in _terms(terms):
        if not (-j in offset and j in offset):
            raise ValueError("missing reciprocal sidebands")
        factors = weight*np.exp(-1j*angle*offset)*(abs(offset) == j)
        parts.append(slope*factors[None, :, None])
    fields = np.stack(parts)
    if not np.isfinite(fields).all() or not np.isfinite(fields.sum(axis=0)).all():
        raise ArithmeticError("nonfinite superposition")
    return fields, fields.sum(axis=0)


def response(*, terms, core, spin, **grid):
    """Uniform reference. Return m, cosines, solid-angle weights, parts, sum."""
    terms = list(terms)
    orders = sorted({j for j, _, _ in _terms(terms)})
    m, mu, w, slope = derivative(core=core, edge=core, spin=spin, harmonics=orders,
                                  radial_profile=ramp, **grid)
    return m, mu, w, *superpose(m, slope, spin, terms)
