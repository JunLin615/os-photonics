"""Continuous-time free modes of a finite-volume photothermal linearization."""
from .film_loads import _finite
from .guided_feedback import pump_jacobian


def _mesh(thermal, support_cells):
    import numpy as np

    cap, area = thermal["cap"], thermal["area_m2"]
    n = thermal["count"]
    if (not all(type(v) is int and v > 0 for v in (n, support_cells))
            or not all(_finite(v) and v > 0 for v in (area, thermal["height_m"], cap["thickness_m"],
                    cap["conductivity_W_mK"], cap["capacity_J_m3K"],
                    thermal["conductivity_W_mK"], thermal["capacity_J_m3K"]))
            or not _finite(cap["contact_m2K_W"]) or cap["contact_m2K_W"] < 0):
        raise ValueError("check heat capacity, conductivity, dimensions, contact and grid counts")
    widths = np.repeat([cap["thickness_m"]/n, thermal["height_m"]/support_cells], [n, support_cells])
    capacities = area*widths*np.repeat([cap["capacity_J_m3K"], thermal["capacity_J_m3K"]], [n, support_cells])
    halves = widths/(2*area*np.repeat([cap["conductivity_W_mK"], thermal["conductivity_W_mK"]],
                                     [n, support_cells]))
    # Last row is a half cell to the prescribed bath. No front link.
    links = halves+np.r_[halves[1:], 0.]
    links[n-1] += cap["contact_m2K_W"]/area
    return capacities, links


def _generator(capacities, links, derivative):
    import numpy as np

    conductance = 1/links
    matrix = -np.diag(conductance+np.r_[0., conductance[:-1]])
    matrix += np.diag(conductance[:-1], 1)+np.diag(conductance[:-1], -1)
    n = len(derivative)
    matrix[:n, :n] += derivative
    matrix /= np.sqrt(np.outer(capacities, capacities))
    return matrix


def _spectrum(capacities, links, derivative):
    import numpy as np

    matrix = _generator(capacities, links, derivative)
    values, vectors = np.linalg.eig(matrix)
    i = np.argmax(values.real)
    rate, mode = values[i], vectors[:, i]
    defect = np.linalg.norm(matrix @ mode-rate*mode)
    norm = abs(rate)*np.linalg.norm(mode)
    bound = np.linalg.eigvalsh((matrix+matrix.T)/2)[-1]
    return dict(rates_per_s=values, dominant_per_s=rate, mode_K=mode/np.sqrt(capacities),
                relative_residual=defect/norm if norm else np.inf, energy_rate_per_s=bound)


def free_heat(*, pump, thermal, incident_W, bath_K, support_cells, tolerance_K, steps,
              multiplier=1., difference_K=None):
    """Linearize the lumped cell powers on a steady branch.

    The multiplier scales the differential response only. difference_K
    selects a centered optical Jacobian instead of analytic derivatives.
    Rates are eigenvalues for exp(rate*t), including all discrete modes.
    """
    import numpy as np
    from .guided_time import _absorption

    capacities, links = _mesh(thermal, support_cells)
    if (not all(_finite(v) and v > 0 for v in (incident_W, bath_K, tolerance_K))
            or type(steps) is not int or steps < 1 or not _finite(multiplier)
            or (difference_K is not None and (not _finite(difference_K) or difference_K <= 0))
            or not np.isclose(thermal["cap"]["thickness_m"], pump["thickness_nm"]*1e-9,
                              rtol=1e-12, atol=0)):
        raise ValueError("check drive, bath, optical thickness, iteration and derivative settings")
    n = thermal["count"]
    t = np.full(n, float(bath_K))
    lo, hi = pump["valid_K"]
    for i in range(steps):
        loss, jac = pump_jacobian(**pump, temperature_K=t)
        flux = incident_W*np.cumsum(np.pad(loss, (0, support_cells)))
        updated = bath_K+np.cumsum((links*flux)[::-1])[::-1][:n]
        if not lo <= updated.min() <= updated.max() <= hi:
            return dict(status="unresolved_range")
        residual = max(abs(updated-t))
        if residual <= tolerance_K:
            break
        t = updated
    else:
        return dict(status="unresolved_steady")
    if difference_K is not None:
        if t.min()-difference_K < lo or t.max()+difference_K > hi:
            return dict(status="unresolved_derivative_range")
        offsets = difference_K*np.eye(n)
        jac = (_absorption(pump, t+offsets)-_absorption(pump, t-offsets)).T/(2*difference_K)
    if not np.isfinite(jac).all():
        return dict(status="unresolved_derivative")
    modes = _spectrum(capacities, links, incident_W*multiplier*jac)
    return dict(status="computed", temperature_K=t, residual_K=residual, iterations=i+1, **modes)
