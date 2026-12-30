"""Thin periodic optical power quadratures before thermal exchange."""


def reduce_rings(*, points_m, power_W, azimuth, count, method="fourier"):
    """Resample odd, equispaced azimuth blocks and conserve aggregate power.

    Input positions and integrated watts are in ring-major order, without
    repeating the endpoint. Interpolate all three coordinates periodically
    as well. Inspect geometry and moments before using the returned points.
    """
    import numpy as np

    if (type(azimuth) is not int or type(count) is not int or azimuth % 2 != 1
            or not 3 <= count <= azimuth or method not in ("nearest", "fourier")):
        raise ValueError("expected odd input grid and 3 to azimuth output nodes")
    p, w = np.asarray(points_m, float), np.asarray(power_W, float)
    if (w.ndim != 1 or not len(w) or len(w) % azimuth or p.shape != (len(w), 3)
            or not np.isfinite(p).all() or not (w >= 0).all()
            or not 0 < w.sum() < np.inf):
        raise ValueError("expected complete rings and positive aggregate power")
    angles = np.arange(count)/count
    if method == "nearest":
        indices = np.rint(azimuth*angles).astype(int)
        xyz = p.reshape(-1, azimuth, 3)[:, indices]
        power = w.reshape(-1, azimuth)[:, indices]
    else:
        # Odd grid has no unpaired Nyquist mode. The Dirichlet kernel
        # reconstructs every supplied Fourier component before resampling.
        delta = angles[:, None]-np.arange(azimuth)/azimuth
        transform = np.sinc(azimuth*delta)/np.sinc(delta)
        xyz = transform@p.reshape(-1, azimuth, 3)
        power = w.reshape(-1, azimuth)@transform.T
    xyz = xyz.reshape(-1, 3)
    raw = power.ravel()*(azimuth/count)
    if not np.isfinite(xyz).all() or not np.isfinite(raw.sum()):
        raise ArithmeticError("nonfinite resampling")
    if raw.min() < 0 or not raw.sum() > 0:
        return dict(status="unresolved", min_W=float(raw.min()), raw_W=float(raw.sum()))
    result = (raw/raw.sum())*w.sum()
    if not np.isfinite(result.sum()) or not result.sum() > 0:
        raise ArithmeticError("unresolved normalized power")
    return dict(status="computed", points_m=xyz, power_W=result,
                raw_W=float(raw.sum()), total_W=float(result.sum()))
