"""Conditional separation of two complex drives using calibrated optical sidebands."""
from .film_loads import _finite


def separate_sidebands(*, source, rows):
    """Enclose support and coating AC multipliers from bounded complex amplitudes.

    Each row specifies sign ('positive' or 'negative'), observed, support
    and coating amplitudes, with independent absolute disk radii named
    observed_error, support_error and coating_error. Supply negative
    sidebands in the original optical convention without conjugation.
    The enclosure applies to any feasible pair and need not be attainable.
    """
    import numpy as np

    if not isinstance(source, str) or not source.strip() or not isinstance(rows, (list, tuple)) or not rows:
        raise ValueError("name the calibrated series and supply one or more observations")
    values, errors = [], []
    for row in rows:
        if row["sign"] not in ("positive", "negative"):
            raise ValueError("need the modulation sign of each field amplitude")
        vals, radii = [], []
        for key in ("observed", "support", "coating"):
            v, e = row[key], row[key+"_error"]
            if (not isinstance(v, (float, int, complex)) or isinstance(v, bool)
                    or not np.isfinite(v) or not _finite(e) or e < 0):
                raise ValueError("finite complex amplitudes and nonnegative absolute errors required")
            vals.append(complex(v) if row["sign"] == "positive" else complex(v).conjugate())
            radii.append(e)
        values.append(vals)
        errors.append(radii)

    y, a = np.array(values)[:, 0], np.array(values)[:, 1:]
    eps, delta = np.array(errors, float)[:, 0], np.array(errors, float)[:, 1:]
    u, s, vh = np.linalg.svd(a, full_matrices=False)
    report = dict(source=source, singular_values=s.tolist())
    if len(s) < 2 or s[1] <= 1e-12*s[0]:
        return dict(report, status="unresolved", reason="rank")
    inverse = (vh.conj().T/s) @ u.conj().T
    center = inverse @ y
    # Account for the numerically computed left inverse defect and
    # for uncertainty multiplying the unknown displacement from center.
    residual = y-a @ center
    gain = abs(np.eye(2)-inverse @ a)+abs(inverse) @ delta
    base = abs(inverse @ residual)+abs(inverse) @ (eps+delta @ abs(center))
    if not np.isfinite(gain).all() or not np.isfinite(base).all():
        return dict(report, status="unresolved", reason="nonfinite")
    rho = float(max(abs(np.linalg.eigvals(gain))))
    report.update(center=center.tolist(), contraction=rho)
    if rho >= 1-1e-12:
        return dict(report, status="unresolved", reason="noncontractive")
    radius = np.linalg.solve(np.eye(2)-gain, base)
    if not np.isfinite(radius).all() or min(radius) < 0:
        return dict(report, status="unresolved", reason="invalid radius")
    # A necessary row-wise consistency check for overdetermined data.
    allowed = eps+abs(a) @ radius+delta @ (abs(center)+radius)
    rounding = 64*np.finfo(float).eps*(abs(y)+abs(a) @ abs(center))
    failed = np.flatnonzero(abs(residual) > allowed+rounding)
    if len(failed):
        return dict(report, status="incompatible", rows=failed.tolist())
    return dict(report, status="bounded", radius=radius.tolist())
