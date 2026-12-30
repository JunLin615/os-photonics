"""Two independent reference changes in differenced calibration data."""
import numpy as np


def bound(*, covariance, coefficients, drift_coefficients, shift, reference_error,
          panels, radius, tolerance, support=False):
    """Same-film separation. Last two channels are independent reference differences."""
    cov, b, h = [np.asarray(x, float) for x in (covariance, coefficients, drift_coefficients)]
    if (b.ndim != 2 or b.shape[1] != 2 or len(b) < 3 or h.shape != b.shape
            or cov.shape != (len(b),)*2 or not np.array_equal(cov, cov.T)
            or not all(np.isfinite(x).all() for x in (b, h, cov)) or np.any(b[-2:])
            or np.any(cov[-2:, :-2]) or cov[-2, -1] != 0
            or type(panels) is not int or panels < 3 or not 0 <= reference_error < np.inf
            or not 0 < shift < np.inf or not 0 <= radius < np.inf or not 0 <= tolerance < np.inf):
        raise ValueError("invalid design or reference block")
    root = np.linalg.cholesky(cov)
    a, change = [np.linalg.solve(root, m) for m in (b, h)]
    cancel = np.linalg.lstsq(a, change, rcond=None)[0]
    phase = np.arange(panels)*(2*np.pi/panels)
    drift = shift*np.stack((np.cos(phase), np.sin(phase)))
    errors = np.clip(-h[-2:]@drift, -2*reference_error, 2*reference_error)
    residual = change@drift
    residual[-2:] += errors/np.diag(root)[-2:, None]
    factors = -cancel@drift
    lower_grid = np.linalg.norm(residual+a@factors, axis=0)
    clipped = np.clip(factors, -2., 2.)
    upper_grid = np.linalg.norm(residual+a@clipped, axis=0)
    # Distance to a fixed convex set is 1-Lipschitz. Project away the
    # unbounded initial factor first, then cover each half grid step.
    cost = 2*shift*np.sin(np.pi/(2*panels))*np.linalg.norm(change-a@cancel, 2)
    lower = max(0., float(lower_grid.min()-cost))
    chord_lower = lower
    if support:
        # The unit residual is orthogonal to the initial-factor space.
        # Its projection bounds the distance throughout the angular cell.
        axis = np.divide(residual+a@factors, lower_grid,
                         out=np.zeros_like(residual), where=lower_grid > 0)
        coeff = (change-a@cancel).T@axis
        x = np.sum(coeff*drift, axis=0)
        y = coeff[1]*drift[0]-coeff[0]*drift[1]
        angle = np.pi/panels
        endpoints = x*np.cos(angle)-abs(y)*np.sin(angle)
        stationary = (x <= 0) & (abs(y)*np.cos(angle) <= -x*np.sin(angle))
        smallest = np.where(stationary, -np.hypot(x, y), endpoints)
        penalty = 2*reference_error*np.sum(abs(axis[-2:])/np.diag(root)[-2:, None], axis=0)
        lower = max(lower, float(np.min(smallest-penalty)))
    i = upper_grid.argmin()
    upper = float(upper_grid[i])
    if not np.isfinite([lower, upper, cost]).all():
        raise ArithmeticError("unresolved reference change")
    status = ("separated" if lower > 2*radius+tolerance else
              "overlap" if upper < 2*radius-tolerance else "unresolved")
    return dict(status=status, lower=lower, upper=upper, angular_error=float(cost),
                chord_lower=chord_lower,
                first_factor=(clipped[:, i]/2).tolist(), first_reference=(errors[:, i]/2).tolist(),
                drift=drift[:, i].tolist())
