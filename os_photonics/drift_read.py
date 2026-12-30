"""Profile bounded calibration errors and free two-mode drift against readings."""


def solve(*, source, kind, predictions, observed, covariance, coefficients, drift_coefficients,
          reference_changes, radius, tolerance):
    """Fit each film twice under a shared Euclidean noise budget."""
    try:
        import numpy as np
        from scipy.optimize import lsq_linear
    except ModuleNotFoundError as exc:
        if exc.name not in ("numpy", "scipy"):
            raise
        return dict(status="missing_dependency", package=exc.name)
    p, y, c, b, h, e = [np.asarray(v, float) for v in
                        (predictions, observed, covariance, coefficients, drift_coefficients, reference_changes)]
    if (not isinstance(source, str) or not source.strip() or kind not in ("measured", "synthetic")
            or y.ndim != 1 or not len(y) or p.ndim != 2 or not len(p) or p.shape[1] != len(y)
            or c.shape != (len(y), len(y)) or not np.array_equal(c, c.T)
            or b.shape != (len(y), 2) or h.shape != b.shape or e.ndim != 2 or e.shape[0] != len(y)
            or not all(np.isfinite(x).all() for x in (p, y, c, b, h, e))
            or not 0 <= tolerance < radius < np.inf):
        raise ValueError("invalid provenance, readings, calibration or metric")
    root = np.linalg.cholesky(c)
    bounded = np.linalg.solve(root, np.column_stack((b, e)))
    free = np.linalg.solve(root, h)
    u, s, _ = np.linalg.svd(free, full_matrices=False)
    if len(s) < 2 or s[-1] <= s[0]*1e-12:
        return dict(status="unresolved", reason="drift directions not resolved")

    def profile(z, moving):
        def project(x):
            return x-u@(u.T@x) if moving else x

        a, target = project(bounded), project(z)
        fit = lsq_linear(a, target, bounds=(-1., 1.), method="bvls")
        factors = np.clip(fit.x, -1., 1.)
        remainder = z-bounded@factors
        drift = np.linalg.lstsq(free, remainder, rcond=None)[0] if moving else np.zeros(2)
        upper = float(np.linalg.norm(remainder-free@drift))
        normal = target-a@factors
        normal /= max(float(np.linalg.norm(normal)), 1e-30)
        lower = max(0., float(normal@target-np.sum(abs(normal@a))))
        if not np.isfinite([upper, lower]).all() or lower > upper+tolerance:
            raise ArithmeticError("unresolved distance")
        status = ("compatible" if upper < radius-tolerance else
                  "excluded" if lower > radius+tolerance else "unresolved")
        return dict(status=status, lower=lower, upper=upper, initial=factors[:2].tolist(),
                    reference=factors[2:].tolist(), drift=drift.tolist(), converged=bool(fit.success))

    records = []
    for i, row in enumerate(p):
        z = np.linalg.solve(root, y-row)
        records.append(dict(index=i, stable=profile(z, False), free=profile(z, True)))
    stable = [r["stable"]["status"] for r in records]
    free_status = [r["free"]["status"] for r in records]
    if "compatible" in stable:
        status = "stable_possible"
    elif all(x == "excluded" for x in free_status):
        status = "incompatible"
    elif all(x == "excluded" for x in stable) and "compatible" in free_status:
        status = "drift_required"
    else:
        status = "unresolved"
    return dict(status=status, source=source, kind=kind, records=records)


if __name__ == "__main__":
    import json
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
