"""Mechanical reaction of a bonded, zero-expansion guided elastic film."""

from .film_loads import _finite


def bond(*, lateral, omega, support_m_Pa, thickness_m, E_Pa, nu, density_kg_m3, mass_per_s,
         approximation="finite"):
    """Return the heat and pressure response multipliers and slice extension kernel."""
    import numpy as np

    if (not all(_finite(v) and v > 0 for v in (thickness_m, E_Pa, density_kg_m3))
            or not _finite(nu) or not -1 < nu < .5 or not _finite(mass_per_s) or mass_per_s < 0
            or approximation not in ("finite", "sheet")):
        raise ValueError("need physical guided film constants and finite or sheet approximation")
    mu = E_Pa/(2*(1+nu))
    axial = 2*mu*(1-nu)/(1-2*nu)
    d = thickness_m
    density = mu*lateral+density_kg_m3*(-omega**2+1j*omega*mass_per_s)
    x = d*np.sqrt(density/axial)
    den = 1+np.exp(-2*x)
    if approximation == "finite":
        if np.any(abs(den) < 1e-12):
            raise ValueError("unresolved free-face film pole")
        transmission = 2*np.exp(-x)/den
        stiffness = d*density*np.divide(np.tanh(x), x, out=np.ones_like(x), where=x != 0)
    else:
        transmission = 1.
        stiffness = d*density
    divisor = 1+support_m_Pa*stiffness
    if np.any(abs(divisor) < 1e-12) or not np.isfinite(divisor).all():
        raise ValueError("unresolved coupled mechanical pole")

    def extensions(base, pressure, count):
        # Difference of displacements at successive interfaces from
        # exposed face inward. Factor out all growing exponentials.
        if approximation == "sheet":
            for _ in range(count):
                yield np.zeros_like(base)
            return
        step = -np.expm1(-x/count)
        ratio = np.divide(step, x, out=np.full_like(x, 1/count), where=x != 0)
        for j in range(count):
            lo, hi = j/count, (j+1)/count
            first = np.exp(-x*(1-hi))*(-np.expm1(-x*(hi+lo)))*step
            second = ratio*(np.exp(-x*lo)+np.exp(-x*(2-hi)))
            yield (base*first-pressure*(d/axial)*second)/den
    return 1/divisor, transmission/divisor, extensions
