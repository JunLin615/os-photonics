"""Small-signal phasors about the continuous steady depth branch."""
from .film_loads import _finite
from .guided_depth_index import depth_index


def _controls(spline, x):
    """Bernstein controls of each Hermite cubic, componentwise."""
    import numpy as np
    y = spline(x)
    tangent = spline(x, 1)
    step = np.diff(x)/3
    return np.array([y[:-1], y[:-1]+step*tangent[:-1],
                     y[1:]-step*tangent[1:], y[1:]])


def depth_harmonic(*, peak_W, frequency_Hz, frozen=False, **settings):
    """Solve the depth_index branch and its linear modulation response.

    Real incident peak_W drives exp(+i Omega t) phasors. Return the
    complex front temperature, integrated absorption and heat entering
    the support. frozen disables differential optical feedback only.
    """
    import numpy as np
    from scipy.integrate import solve_bvp
    from scipy.interpolate import CubicHermiteSpline
    from .guided_cap import tanhc

    thermal, pump = settings["thermal"], settings["pump"]
    film = thermal["cap"]
    power = settings["incident_W"]
    if (not _finite(frequency_Hz) or frequency_Hz < 0 or type(frozen) is not bool
            or not _finite(power) or not _finite(peak_W) or not 0 < peak_W <= power
            or not all(_finite(v["capacity_J_m3K"]) and v["capacity_J_m3K"] > 0 for v in (thermal, film))):
        raise ValueError("check frequency, drive, feedback switch and capacities")
    steady = depth_index(**settings)
    if steady["status"] != "computed":
        return dict(status=steady["status"], stage="steady")
    d, area = film["thickness_m"], thermal["area_m2"]
    resistance = d/(film["conductivity_W_mK"]*area)
    omega = 2*np.pi*frequency_Hz
    height, k = thermal["height_m"], thermal["conductivity_W_mK"]
    arg = height*np.sqrt(1j*omega*thermal["capacity_J_m3K"]/k)
    rear = (film["contact_m2K_W"]+height*tanhc(arg)/k)/area
    storage = 1j*omega*film["capacity_J_m3K"]*area*d
    b = 2*np.pi*pump["thickness_nm"]/pump["wavelength_nm"]
    slope = complex(pump["dn_dK"], pump["dk_dK"])
    # Reconstruct the steady cubic from endpoint values and derivatives.
    x = steady["depth_m"]/d
    x[-1] = 1.
    electric = CubicHermiteSpline(x, steady["electric"], 1j*b*steady["magnetic"])
    temp = CubicHermiteSpline(x, steady["temperature_K"], -resistance*steady["conducted_W"])

    def ode(s, y):
        e = electric(s)
        n = complex(*pump["n"])+slope*(temp(s)-pump["reference_K"])
        z = n*n
        dz = 2*n*(0 if frozen else slope)
        # Real and imaginary optical quadratures each have a complex
        # thermal-frequency phasor. Do not conjugate the phasors.
        er, ei, hr, hi, theta, flux, absorbed = y
        dr = z.real*er-z.imag*ei+(dz*e).real*theta
        di = z.imag*er+z.real*ei+(dz*e).imag*theta
        source = b*z.imag*abs(e)**2*peak_W
        loss = source+b*power*(dz.imag*abs(e)**2*theta+2*z.imag*(e.real*er+e.imag*ei))
        return np.array([-b*hi, b*hr, -b*di, b*dr, -resistance*flux, loss-storage*theta, loss])

    def ends(a, c):
        substrate = pump["substrate_n"]
        return np.array([a[0]+a[2], a[1]+a[3], c[2]-substrate*c[0], c[3]-substrate*c[1],
                         a[5], c[4]-rear*c[5], a[6]])

    grid = np.linspace(0., 1., settings["nodes"])
    result = solve_bvp(ode, ends, grid, np.zeros((7, len(grid)), complex),
                       tol=settings["tolerance"], max_nodes=settings["max_nodes"])
    info = dict(nodes=len(result.x), steady_nodes=len(x))
    if not result.success or not np.isfinite(result.sol.c).all():
        return dict(info, status="unresolved", stage="harmonic")
    amplitude = CubicHermiteSpline(result.x, result.y[4], result.yp[4])
    dc = _controls(temp, x)
    peak = abs(_controls(amplitude, result.x)).max()
    lo, hi = pump["valid_K"]
    if dc.min()-peak < lo or dc.max()+peak > hi:
        return dict(info, status="unresolved_range", stage="harmonic")
    return dict(info, status="computed", top_K=result.y[4, 0], support_W=result.y[5, -1],
                absorbed_W=result.y[6, -1], temperature_interval_K=(dc.min()-peak, dc.max()+peak))
