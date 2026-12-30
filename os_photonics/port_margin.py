"""Design one coherent receiver against two finite families of uncertain fields."""
import numpy as np


def _hull(points, weights):
    """Move toward the affine minimum, dropping vertices at the first zero weight."""
    while len(points) > 1:
        a = (points[1:]-points[0]).T
        rhs = -points[0]
        x = np.linalg.lstsq(np.vstack([a.real, a.imag]), np.r_[rhs.real, rhs.imag], rcond=None)[0]
        target = np.r_[1-x.sum(), x]
        if min(target) >= 0:
            weights = target
            break
        negative = np.flatnonzero(target < 0)
        ratios = weights[negative]/(weights[negative]-target[negative])
        i = np.argmin(ratios)
        weights += ratios[i]*(target-weights)
        weights[negative[i]] = 0.
        active = weights > 0
        points, weights = points[active], weights[active]
        weights /= weights.sum()
    return points, weights/weights.sum()


def design(*, first, second, reject, gain_error, field_error, iterations=256, corrective=False):
    """Maximize worst signed real amplitude separation after one exact null.

    For each nominal field f allow (1+c)f+b, |c|<=gain_error and
    ||b||<=field_error*||f||. The null removes the span of reject,
    before searching the complex unit ball of receiver vectors.
    """
    a, b, ref = [np.asarray(v, complex) for v in (first, second, reject)]
    if (ref.ndim != 1 or not ref.size or any(t.ndim != 2 or not len(t)
            or t.shape[1] != len(ref) for t in (a, b))
            or not all(np.isfinite(x).all() for x in (a, b, ref, gain_error, field_error))
            or type(corrective) is not bool or min(gain_error, field_error) < 0 or type(iterations) is not int or iterations <= 0):
        raise ValueError("expected two finite families, a rejection vector and nonnegative errors")
    scale = np.linalg.norm(ref)
    if not 0 < scale < np.inf:
        raise ValueError("expected nonzero finite rejection norm")
    ref = ref/scale

    def project(f):
        return f-(f@ref.conj())[..., None]*ref

    def prepare(f):
        normalized = f/scale
        return project(project(normalized)), field_error*np.linalg.norm(normalized, axis=1)

    left, right = prepare(a), prepare(b)

    def point(group, v):
        # Minimize Re(v†f) over one union of complex gain disks and
        # additive balls. v is a unit vector in the null subspace.
        f, e = group
        z = f@v.conj()
        i = np.argmin(z.real-gain_error*abs(z)-e)
        c = -gain_error*z[i].conjugate()/abs(z[i]) if z[i] else 0.
        return (1+c)*f[i]-e[i]*v

    # A convex mixture of differences bounds every unit receiver's
    # minimum gap by its norm. The worst point for a trial receiver
    # gives a matching lower bound when the projection is optimal.
    d = right[0].mean(axis=0)-left[0].mean(axis=0)
    points, weights = d[None], np.ones(1)
    lower, best = 0., None
    for step in range(iterations):
        size = np.linalg.norm(d)
        if size <= 1e-14:
            break
        v = project(d)/size
        v /= np.linalg.norm(v)
        extreme = point(right, v)-point(left, -v)
        gap = np.vdot(v, extreme).real
        if gap > lower:
            lower, best = gap, v
        delta = d-extreme
        denom = np.vdot(delta, delta).real
        if size-lower <= 1e-12 or not denom:
            break
        if corrective:
            points, weights = _hull(np.vstack([points, extreme]), np.r_[weights, 0.])
            d = weights@points
        else:
            d -= np.clip(np.vdot(d, delta).real/denom, 0., 1.)*delta
    upper = np.linalg.norm(d)
    if not np.isfinite(upper) or upper+1e-12 < lower:
        raise ArithmeticError("inconsistent margin bounds")
    return dict(mode=best, lower=float(lower*scale), upper=float(max(upper, lower)*scale),
                iterations=step+1, status="positive" if best is not None else "unresolved")
