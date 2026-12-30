"""Capacity-norm perturbation gains at regularly spaced drive phases."""
from .guided_galerkin import _prepare


def transient(*, time_steps, divisions, **settings):
    """Compare sampled propagator norms with the full-period spectral radius."""
    import numpy as np
    from scipy.linalg import expm
    if (type(time_steps) is not int or type(divisions) is not int or divisions < 1
            or time_steps < 1 or time_steps % divisions):
        raise ValueError("need an integer number of steps per division")
    base = _prepare(**settings)
    if base["status"] != "computed":
        return base
    matrices = base["matrices"]
    generators = matrices((np.arange(time_steps)+.5)/time_steps)
    dt = 1/(settings["frequency_Hz"]*time_steps)
    log_norm = np.linalg.eigvalsh(.5*(generators+generators.transpose(0, 2, 1)))[:, -1]
    chunks = []
    eye = np.eye(len(generators[0]))
    for block in np.split(generators, divisions):
        product = eye
        for generator in block:
            product = expm(dt*generator) @ product
        chunks.append(product)
    gains = np.empty((divisions, divisions))
    peak = -1.
    for start in range(divisions):
        product = eye
        for j in range(divisions):
            product = chunks[(start+j) % divisions] @ product
            if not np.isfinite(product).all():
                return dict(status="unresolved_period")
            u, s, vh = np.linalg.svd(product)
            gains[start, j] = s[0]
            if s[0] > peak:
                peak = s[0]
                witness = dict(start_cycles=start/divisions, duration_cycles=(j+1)/divisions,
                               initial=vh[0], final=s[0]*u[:, 0])
        if start == 0:
            radius = max(abs(np.linalg.eigvals(product)))
    return dict(status="computed", gains=gains, peak=peak, witness=witness, radius=radius,
                log_norm_per_s=log_norm, matrices=matrices)
