"""Continuous steady thermo-optic feedback in one absorbing film."""
from .film_loads import _finite
from .guided_feedback import pump_jacobian


def depth_index(*, pump, thermal, incident_W, bath_K, nodes, tolerance, max_nodes):
    """Collocate Maxwell and heat equations at normal vacuum incidence.

    Return depth from the front, unit-incident electric field, vacuum-
    impedance scaled magnetic field, temperature and conducted watts
    toward the substrate on the adaptive mesh. The support ends in a
    fixed bath. No lateral variation, thermal expansion or dynamics.
    """
    import numpy as np
    from scipy.integrate import solve_bvp
    from scipy.interpolate import PPoly

    area = thermal["area_m2"]
    film = thermal["cap"]
    height = film["thickness_m"]
    contact = film["contact_m2K_W"]
    if (not all(_finite(v) and v > 0 for v in (area, height, film["conductivity_W_mK"],
            thermal["height_m"], thermal["conductivity_W_mK"], incident_W, bath_K, tolerance))
            or not _finite(contact) or contact < 0
            or type(nodes) is not int or type(max_nodes) is not int or not 2 <= nodes <= max_nodes
            or tolerance < 100*np.finfo(float).eps):
        raise ValueError("check steady thermal parameters, mesh and drive")
    pump_jacobian(**pump, temperature_K=[bath_K])
    if not np.isclose(pump["thickness_nm"]*1e-9, height, rtol=1e-12, atol=0):
        raise ValueError("optical and thermal thickness must agree")
    lo, hi = pump["valid_K"]
    slope = complex(pump["dn_dK"], pump["dk_dK"])
    base = complex(*pump["n"])
    phase = 2*np.pi*pump["thickness_nm"]/pump["wavelength_nm"]
    face = incident_W*height/(area*film["conductivity_W_mK"])
    back = incident_W*(contact+thermal["height_m"]/thermal["conductivity_W_mK"])/area

    def ode(x, y):
        # Clipping bounds the nonlinear search only. Reject an out-of-range
        # interpolant before returning any physical field or temperature.
        n = base+slope*(np.clip(bath_K+y[4], lo, hi)-pump["reference_K"])
        e, h = y[0]+1j*y[1], y[2]+1j*y[3]
        de, dh = 1j*phase*h, 1j*phase*n**2*e
        return np.array([de.real, de.imag, dh.real, dh.imag, -face*y[5],
                         phase*(n**2).imag*abs(e)**2])

    def ends(a, b):
        rear = pump["substrate_n"]
        return np.array([a[0]+a[2]-2, a[1]+a[3], b[2]-rear*b[0], b[3]-rear*b[1],
                         a[5], b[4]-back*b[5]])

    x = np.linspace(0., 1., nodes)
    guess = np.zeros((6, nodes))
    guess[0] = guess[2] = 1.
    result = solve_bvp(ode, ends, x, guess, max_nodes=max_nodes, tol=tolerance)
    info = dict(nodes=len(result.x), iterations=result.niter)
    if not result.success or not np.isfinite(result.sol.c).all():
        return dict(info, status="unresolved")
    # Include all interior extrema, even in unsampled regions.
    rise = PPoly(result.sol.c[:, :, 4], result.x, extrapolate=False)
    roots = rise.derivative().roots()
    temperatures = bath_K+np.r_[result.y[4], rise(roots[np.isfinite(roots)])]
    if not np.isfinite(temperatures).all():
        return dict(info, status="unresolved")
    if temperatures.min() < lo or temperatures.max() > hi:
        return dict(info, status="unresolved_range")
    a, b, c, d, temp, flux = result.y
    return dict(info, status="computed", depth_m=height*result.x, electric=a+1j*b, magnetic=c+1j*d,
                temperature_K=bath_K+temp, conducted_W=incident_W*flux,
                top_K=float(bath_K+temp[0]), absorbed_W=float(incident_W*flux[-1]),
                residual=float(max(result.rms_residuals)))
