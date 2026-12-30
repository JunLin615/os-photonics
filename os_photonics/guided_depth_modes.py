"""Free photothermal modes by a continuous-depth boundary determinant."""
from .film_loads import _finite
from .guided_depth_index import depth_index


def depth_modes(*, steps, multiplier=1., **settings):
    """Build a vectorized characteristic function for rates s in exp(s*t).

    Assumes instantaneous optical response. The multiplier scales just
    the variation of the index in the first-order equations. The returned
    determinant vanishes for free modes. No root isolation is implied.
    """
    import numpy as np
    from scipy.interpolate import CubicHermiteSpline

    thermal, pump = settings["thermal"], settings["pump"]
    film = thermal["cap"]
    if (not _finite(multiplier) or type(steps) is not int or steps < 1
            or not all(_finite(v["capacity_J_m3K"]) and v["capacity_J_m3K"] > 0 for v in (film, thermal))):
        raise ValueError("check derivative multiplier, film steps and capacities")
    dc = depth_index(**settings)
    if dc["status"] != "computed":
        return dict(status=dc["status"], stage="steady")
    b = 2*np.pi*pump["thickness_nm"]/pump["wavelength_nm"]
    d, area = film["thickness_m"], thermal["area_m2"]
    resistance = d/(area*film["conductivity_W_mK"])
    capacity = area*d*film["capacity_J_m3K"]
    h, k = thermal["height_m"], thermal["conductivity_W_mK"]
    x = dc["depth_m"]/d
    x[-1] = 1.
    grid = np.linspace(0., 1., 2*steps+1)
    e = CubicHermiteSpline(x, dc["electric"], 1j*b*dc["magnetic"])(grid)
    t = CubicHermiteSpline(x, dc["temperature_K"], -resistance*dc["conducted_W"])(grid)
    slope = complex(pump["dn_dK"], pump["dk_dK"])
    n = complex(*pump["n"])+slope*(t-pump["reference_K"])
    z, dz = n*n, 2*n*slope*multiplier
    q = b*settings["incident_W"]
    # State: two electric and two magnetic quadratures, kelvin, watts.
    # Thermal amplitudes can be complex even though quadratures are real.
    a = np.zeros((len(grid), 6, 6))
    a[:, 0, 3], a[:, 1, 2] = -b, b
    a[:, 2, 0], a[:, 2, 1], a[:, 2, 4] = -b*z.imag, -b*z.real, -b*(dz*e).imag
    a[:, 3, 0], a[:, 3, 1], a[:, 3, 4] = b*z.real, -b*z.imag, b*(dz*e).real
    a[:, 4, 5] = -resistance
    a[:, 5, 0], a[:, 5, 1] = 2*q*z.imag*e.real, 2*q*z.imag*e.imag
    a[:, 5, 4] = q*dz.imag*abs(e)**2
    start = np.eye(6, 3)
    start[2:4] = -start[:2]
    start[4, 2] = 1.
    dx = 1./steps

    def determinant(rates_per_s):
        s = np.asarray(rates_per_s, complex)
        if not np.isfinite(s).all():
            raise ValueError("need finite rates")
        column = s.reshape(-1, 1)*capacity

        def rhs(i, v):
            out = a[i] @ v
            out[:, 5] -= column*v[:, 4]
            return out

        y = np.broadcast_to(start, (s.size, 6, 3)).astype(complex)
        for i in range(0, 2*steps, 2):
            r1 = rhs(i, y)
            r2 = rhs(i+1, y+dx*r1/2)
            r3 = rhs(i+1, y+dx*r2/2)
            r4 = rhs(i+2, y+dx*r3)
            y += dx*(r1+2*r2+2*r3+r4)/6
        # Continue through the contact and support to the fixed bath.
        # Both cosh(u) and sinh(u)/u are entire in s. A tanh(u) load
        # instead would introduce poles in the contour calculation.
        u = h*np.sqrt(s.ravel()*thermal["capacity_J_m3K"]/k)
        sinhc = np.sinh(u)/np.where(u == 0, 1., u)
        sinhc[u == 0] = 1.
        rear = y[:, 4]-film["contact_m2K_W"]/area*y[:, 5]
        bath = np.cosh(u)[:, None]*rear-(h/(area*k))*sinhc[:, None]*y[:, 5]
        matrix = y[:, 2:5]-pump["substrate_n"]*y[:, :3]
        matrix[:, 2] = bath
        values = np.linalg.det(matrix).reshape(s.shape)
        if not np.isfinite(values).all():
            raise ArithmeticError("unresolved boundary determinant")
        return values

    return dict(status="computed", steady_nodes=dc["nodes"], determinant=determinant)
