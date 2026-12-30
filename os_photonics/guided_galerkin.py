"""Galerkin period map on the film and support with separate contact traces."""
from .film_loads import _finite
from .guided_depth_cycle import depth_cycle, _grid
from .guided_depth_floquet import _loss


def _basis(degree, fixed):
    import numpy as np
    from numpy.polynomial.legendre import leggauss, legvander, legder
    points, w = leggauss(degree+1)
    p = np.eye(degree+1)
    if fixed:
        # Subtract the next mode so that every polynomial vanishes at +1.
        p = p[:, :-1]-p[:, 1:]
    v = legvander(points, degree) @ p
    dv = 2*legvander(points, degree-1) @ legder(p)
    mass = v.T @ (w[:, None]*v)/2
    stiffness = dv.T @ (w[:, None]*dv)/2
    traces = legvander([-1., 1.], degree) @ p
    return mass, stiffness, traces


def _prepare(*, film_degree, support_degree, multiplier=1., **settings):
    return _trial_space(None, film_degree, support_degree, multiplier, settings)


def _trial_space(base, film_degree, support_degree, multiplier, settings):
    import numpy as np
    from numpy.polynomial.legendre import legvander
    from scipy.linalg import block_diag
    thermal = settings["thermal"]
    cap = thermal["cap"]
    if (not all(type(k) is int and k > 0 for k in (film_degree, support_degree))
            or not _finite(multiplier)
            or not _finite(cap["contact_m2K_W"]) or cap["contact_m2K_W"] <= 0
            or type(settings["degree"]) is not int or settings["degree"] < 2*film_degree):
        raise ValueError("check contact resistance, degrees, and gain")
    if base is None:
        base = depth_cycle(**settings)
        if base["status"] != "computed":
            return dict(status=base["status"], stage="base")
    area = thermal["area_m2"]

    def layer(props, h, degree, fixed):
        mass, stiffness, traces = _basis(degree, fixed)
        return (mass*(area*h*props["capacity_J_m3K"]),
                stiffness*(area*props["conductivity_W_mK"]/h), traces)

    cf, kf, front = layer(cap, cap["thickness_m"], film_degree, False)
    cs, ks, rear = layer(thermal, thermal["height_m"], support_degree, True)
    jump = np.r_[front[-1], -rear[0]]
    conductivity = block_diag(kf, ks)+area*np.outer(jump, jump)/cap["contact_m2K_W"]
    transform = np.linalg.inv(np.linalg.cholesky(block_diag(cf, cs)))
    decay = -transform @ conductivity @ transform.T
    degree = settings["degree"]
    d, _, quad = _grid(degree)
    nodes = -np.cos(np.pi*np.arange(degree+1)/degree)
    basis = legvander(nodes, film_degree) @ transform[:, :film_degree+1].T
    rise = base["rise_fourier_K"]

    def matrices(cycles):
        phase = 2*np.pi*np.atleast_1d(cycles)
        coeff = np.exp(1j*np.outer(phase, np.arange(1, len(rise))))
        temp = settings["bath_K"]+rise[0].real+2*(coeff @ rise[1:]).real
        power = settings["incident_W"]+settings["peak_W"]*np.cos(phase)
        _, jac = _loss(settings["pump"], temp, d, power)
        return decay+multiplier*(basis.T*quad) @ jac @ basis

    return dict(status="computed", matrices=matrices, temperature_interval_K=base["temperature_interval_K"],
                basis=basis, rise=rise, d=d, quad=quad)


def galerkin(*, film_degree, support_degree, time_steps, multiplier=1., start_cycles=0., **settings):
    """Evaluate a capacity-normalized perturbation period map about depth_cycle.

    Positive contact resistance is required. Degrees describe separate
    thermal trial spaces. The multiplier affects only the source variation.
    """
    import numpy as np
    from scipy.linalg import expm
    if (type(time_steps) is not int or time_steps <= 0 or not _finite(start_cycles)
            or not 0 <= start_cycles < 1):
        raise ValueError("check step count and phase")
    base = _prepare(film_degree=film_degree, support_degree=support_degree,
                    multiplier=multiplier, **settings)
    if base["status"] != "computed":
        return base
    generators = base["matrices"](start_cycles+(np.arange(time_steps)+.5)/time_steps)
    dt = 1/(settings["frequency_Hz"]*time_steps)
    period = np.eye(len(generators[0]))
    for generator in generators:
        period = expm(dt*generator) @ period
        if not np.isfinite(period).all():
            return dict(status="unresolved_period")
    spectrum = np.linalg.eigvals(period)
    lead = spectrum[np.argmax(abs(spectrum))]
    if abs(lead) == 0 or not np.isfinite(spectrum).all():
        return dict(status="unresolved_spectrum")
    return dict(status="computed", rate_per_s=settings["frequency_Hz"]*np.log(abs(lead)),
                leading=lead, monodromy=period, temperature_interval_K=base["temperature_interval_K"])
