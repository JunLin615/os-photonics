"""Steady depth-feedback cross-check by back propagation of the scalar field."""
from .film_loads import _finite
from .guided_feedback import pump_jacobian


def shoot(*, pump, thermal, incident_W, bath_K, steps, residual_limit):
    """Use equal RK4 steps from substrate to vacuum and solve two real conditions.

    Field and derivative use fractional depth from vacuum and exp(-i omega t).
    The trial rear electric amplitude fixes the phase. Return reflection at
    the vacuum interface for unit incident amplitude. This is a numerical
    comparison with stage-wise material checks, without a continuum bound.
    """
    import numpy as np
    from scipy.optimize import root

    cap = thermal["cap"]
    area = thermal["area_m2"]
    d = cap["thickness_m"]
    contact = cap["contact_m2K_W"]
    if (type(steps) is not int or steps < 1 or not _finite(contact) or contact < 0
            or not all(_finite(v) and v > 0 for v in (incident_W, bath_K, residual_limit, area, d,
                    thermal["height_m"], thermal["conductivity_W_mK"], cap["conductivity_W_mK"]))):
        raise ValueError("check mesh, steady parameters and residual limit")
    pump_jacobian(**pump, temperature_K=[bath_K])
    if not np.isclose(pump["thickness_nm"]*1e-9, d, rtol=1e-12, atol=0):
        raise ValueError("thermal and optical depths must match")
    film = incident_W*d/(area*cap["conductivity_W_mK"])
    support = incident_W*(contact+thermal["height_m"]/thermal["conductivity_W_mK"])/area
    b = 2*np.pi*pump["thickness_nm"]/pump["wavelength_nm"]
    substrate = pump["substrate_n"]
    n0 = complex(*pump["n"])
    slope = complex(pump["dn_dK"], pump["dk_dK"])
    lo, hi = pump["valid_K"]
    dx = -1./steps

    def propagate(trial):
        u, fraction = map(float, trial)
        total = fraction+substrate*u*u
        lo_seen, hi_seen = hi, lo

        def field(e, v, temp):
            nonlocal lo_seen, hi_seen
            lo_seen, hi_seen = min(lo_seen, temp), max(hi_seen, temp)
            n = n0+slope*(max(lo, min(hi, temp))-pump["reference_K"])
            # Optical plus thermal power is constant through the film.
            heat = total-(v*e.conjugate()).imag/b
            return v, -(b*n)**2*e, -film*heat

        e, v, t = complex(u), 1j*b*substrate*u, bath_K+support*fraction
        for _ in range(steps):
            a1, a2, a3 = field(e, v, t)
            b1, b2, b3 = field(e+dx*a1/2, v+dx*a2/2, t+dx*a3/2)
            c1, c2, c3 = field(e+dx*b1/2, v+dx*b2/2, t+dx*b3/2)
            d1, d2, d3 = field(e+dx*c1, v+dx*c2, t+dx*c3)
            e += dx*(a1+2*b1+2*c1+d1)/6
            v += dx*(a2+2*b2+2*c2+d2)/6
            t += dx*(a3+2*b3+2*c3+d3)/6
        incoming = (e+v/(1j*b))/2
        residual = [abs(incoming)**2-1, total-(v*e.conjugate()).imag/b]
        return residual, incoming, e, t, min(lo_seen, t), max(hi_seen, t)

    fit = root(lambda z: propagate(z)[0], [.6, .2], tol=1e-12)
    residual, incoming, e, top, low, high = propagate(fit.x)
    info = dict(residual=residual, evaluations=fit.nfev)
    if (not np.isfinite([*residual, incoming, e, low, high, top, *fit.x]).all()
            or max(map(abs, residual)) > residual_limit or not 0 <= fit.x[1] <= 1 or not incoming):
        return dict(info, status="unresolved")
    if low < lo or high > hi:
        return dict(info, status="unresolved_range")
    return dict(info, status="computed", top_K=top, absorbed_W=float(incident_W*fit.x[1]),
                reflection=e/incoming-1)
