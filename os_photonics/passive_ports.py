"""Passive completions of exact, possibly incomplete power-wave data."""
import numpy as np


def _array(x):
    a = np.asarray(x, float)
    if a.ndim != 3 or a.shape[-1] != 2 or not np.isfinite(a).all():
        raise ValueError("expected finite real/imaginary pairs")
    return (a[..., 0]+1j*a[..., 1]).T


def _pairs(a):
    return np.stack((a.real, a.imag), axis=-1).tolist()


def solve(*, request, analyzers, tolerance=1e-10):
    """Bound summed real coherent projections on the holdout drives.

    Analyzers are dimensionless complex vectors, one per holdout.
    Treat observations as exact. Tolerance is for numerical diagnostics.
    """
    if (request["task"] != "portfit" or request["phase"] != "exp(-iwt)"
            or request["wave_unit"] != "sqrt(W/m)" or not 0 < tolerance < 1
            or not 0 < request["wavelength_nm"] < np.inf):
        raise ValueError("use canonical portfit units and phase")
    train, held = request["trials"], request["holdout"]
    n = len(request["channels"])
    if (not n or not train or not held or len(set(request["channels"])) != n
            or len(request["reference_planes_nm"]) != n
            or not np.isfinite(request["reference_planes_nm"]).all()
            or any("sigma" in row for row in train+held)):
        raise ValueError("need exact training and holdout records at stated planes")
    x, y, q, data = [_array([row[key] for row in rows]) for rows in (train, held)
                     for key in ("incident", "outgoing")]
    w = _array(analyzers)
    if any(a.shape[0] != n for a in (x, y, q, data)) or w.shape != q.shape:
        raise ValueError("inconsistent channel or trial count")

    def gram(a, b):
        return float(np.linalg.eigvalsh(a.conj().T@a-b.conj().T@b)[0])

    norm = np.linalg.norm
    scale = norm(x, 2)
    if not 0 < scale < np.inf:
        raise ValueError("need nonzero finite training power")
    u, s, vh = np.linalg.svd(x, full_matrices=True)
    rank = int((s > tolerance*s[0]).sum())
    base = ((y@vh[:rank].conj().T)/s[:rank])@u[:, :rank].conj().T
    result = dict(rank=rank, training_gram_min_W_m=gram(x, y),
                  relative_residual=float(norm(base@x-y, 2)/scale),
                  operator_norm=float(norm(base, 2)))
    if result["training_gram_min_W_m"] < -tolerance*scale**2:
        return dict(result, status="incompatible")
    if result["relative_residual"] > tolerance or result["operator_norm"] > 1+tolerance:
        return dict(result, status="unresolved")
    z = u[:, rank:]
    left, gain, _ = np.linalg.svd(base)
    defect = (left*np.sqrt(np.maximum(0., 1-gain**2)))@left.conj().T
    kernel = defect@w@(z.conj().T@q).conj().T
    l, singular, r = np.linalg.svd(kernel, full_matrices=False)
    direction = defect@(l@r)@z.conj().T
    center = np.vdot(w, base@q).real
    radius = singular.sum()
    joint = np.column_stack((x, q))
    minimum = gram(joint, np.column_stack((y, data)))
    result.update(joint_gram_min_W_m=minimum,
                  holdout="incompatible" if minimum < -tolerance*norm(joint, 2)**2 else "consistent",
                  observation=float(np.vdot(w, data).real),
                  bounds=[float(center-radius), float(center+radius)])
    ends = []
    for sign, target in zip((-1, 1), result["bounds"]):
        matrix = base+sign*direction
        residual = float(norm(matrix@x-y, 2)/scale)
        size = float(norm(matrix, 2))
        value = float(np.vdot(w, matrix@q).real)
        if (residual > tolerance or size > 1+tolerance
                or abs(value-target) > tolerance*max(1., abs(target))):
            return dict(result, status="unresolved", bounds=None)
        ends.append(dict(matrix=_pairs(matrix), relative_residual=residual,
                         operator_norm=size, value=value))
    return dict(result, status="computed", endpoints=ends)


if __name__ == "__main__":
    import json
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
