"""Period map error via forward and adjoint dissipation estimates."""
from .film_loads import _finite
from .guided_galerkin import _prepare
from .guided_contraction import _segment_bounds


def period_bound(*, segments, margin_per_s, blocks=1, **settings):
    """Bound induced error relative to the time-continuous Galerkin map."""
    import numpy as np
    from scipy.linalg import expm
    if (type(segments) is not int or segments < 1 or not _finite(margin_per_s)
            or margin_per_s <= 0 or type(blocks) is not int or blocks < 1 or segments % blocks):
        raise ValueError("check segment count, equal blocks and dissipative margin")
    base = _prepare(**settings)
    if base["status"] != "computed":
        return dict(status=base["status"], stage="base")
    dt = 1/(segments*settings["frequency_Hz"])
    eye = np.eye(base["basis"].shape[1])
    size = segments//blocks
    partials, errors = [], []
    for first in range(0, segments, size):
        product = eye
        exponent = eta = 0.
        for start in range(first, first+size, 128):
            mid = (np.arange(start, min(start+128, first+size))+.5)/segments
            row = _segment_bounds(base, mid, segments, settings)
            if row["status"] != "computed":
                return row
            alpha = row["upper_per_s"]+margin_per_s
            exponent += dt*alpha.sum()
            # The symmetric perturbation penalty P also bounds the bilinear
            # error by 2 sqrt((x' P x)(y' P y)). Use a common lower bound
            # for the two dissipations alpha I - sym(A).
            penalty = row["penalty"]
            lower = alpha[:, None, None]*eye-row["sym"]-penalty
            try:
                inverse = np.linalg.inv(np.linalg.cholesky(lower))
            except np.linalg.LinAlgError:
                return dict(status="unresolved_margin")
            normalized = inverse @ penalty @ inverse.transpose(0, 2, 1)
            eta = max(eta, float(np.linalg.eigvalsh(normalized).max()))
            for generator in row["generators"]:
                product = expm(dt*generator) @ product
            if not np.isfinite(product).all():
                return dict(status="unresolved_period")
        error = float(np.exp(exponent)*eta)
        if not np.isfinite(error):
            return dict(status="unresolved_error")
        partials.append(product)
        errors.append(error)
    product, error = _compose(partials, errors)
    if not np.isfinite(error) or not np.isfinite(product).all():
        return dict(status="unresolved_product")
    gain = np.linalg.norm(product, 2)
    return dict(status="computed", monodromy=product, gain=gain,
                error=error, lower=max(0., gain-error), upper=gain+error)



def _compose(partials, errors):
    """Bound errors without replacing every exact nominal product by norm products."""
    import numpy as np
    eye = np.eye(len(partials[0]))
    prefix = eye
    bounds = [1.]
    for i, matrix in enumerate(partials):
        prefix = matrix @ prefix
        # Telescope using exact perturbed prefixes and nominal suffixes.
        suffix = eye
        error = 0.
        for k in range(i, -1, -1):
            error += np.linalg.norm(suffix, 2)*errors[k]*bounds[k]
            suffix = suffix @ partials[k]
        bounds.append(np.linalg.norm(prefix, 2)+error)
    return prefix, float(error)
