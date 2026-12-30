"""Installed common material and phase fit for finite calibrated readings."""


def solve(*, source, keys, samples, phases_rad, offset_rad, readings, errors, tolerance, max_splits):
    """Fit a normalized material coordinate and a shared additive phase offset."""
    if (not isinstance(source, str) or not source.strip() or not isinstance(keys, list)
            or not keys or not all(isinstance(k, str) and k.strip() for k in keys)
            or len(set(keys)) != len(keys)):
        raise ValueError("expected source and distinct quantity labels with units")
    try:
        import numpy as np
    except ModuleNotFoundError as exc:
        if exc.name != "numpy":
            raise
        return dict(status="missing_dependency", package="numpy")
    from .contrast_phase import evaluate, fit_frames, phase_bounds

    def real(data):
        a = np.asarray(data)
        if a.dtype.kind not in "fiu" or not np.isfinite(a).all():
            raise ValueError("expected finite real numbers")
        return a.astype(float)

    table, target, scale = map(real, (samples, readings, errors))
    phases, offset = map(real, (phases_rad, offset_rad))
    if table.shape != (5, 4, len(keys)):
        raise ValueError("expected five material rows, four phases and one value per quantity")
    # A quadratic observation of two interfering arms has no second harmonic.
    mean_gap = .5*(table[:, 0]+table[:, 2])-.5*(table[:, 1]+table[:, 3])
    if np.any(abs(mean_gap) > 1e-12*np.max(abs(table), axis=1)):
        raise ValueError("opposed phase pairs must have a common mean")
    fit = fit_frames(table, phases, target, scale, offset_rad=offset,
                     tolerance=tolerance, max_splits=max_splits, pair_support=True)
    model = evaluate(table, fit["fraction"])
    pred = np.array([phase_bounds(model, phi+fit["offset_rad"], 0.)[0] for phi in phases])
    diff = pred-target
    upper = float(np.max(abs(diff)/scale))
    lower = fit["lower"]
    status = "unresolved"
    if lower <= upper:
        if upper <= 1:
            status = "compatible"
        elif lower > 1:
            status = "excluded"
    return dict(status=status, source=source, keys=keys, fit=fit, checked_upper=upper,
                prediction=pred.tolist(), residual=diff.tolist())


if __name__ == "__main__":
    import json
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
