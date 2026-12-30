"""Small-signal film response from optical flux and accumulated heat storage."""
from .film_loads import _finite
from .guided_shoot import shoot


def flux_shoot(*, pump, thermal, incident_W, peak_W, bath_K, frequency_Hz,
               steps, steady_steps, steady_limit, residual_limit, condition_limit, frozen=False):
    """Forward scalar shooting about a backward-shot steady branch.

    Supply RK4 step counts for the dynamic and steady problems. Report
    exp(+i Omega t) peak phasors, and diagnostics of a three-column
    boundary solve in unit electric amplitudes and kelvin. No stability
    test or bound between RK stages.
    """
    import numpy as np
    film = thermal["cap"]
    if (type(steps) is not int or steps < 1 or type(frozen) is not bool
            or not _finite(frequency_Hz) or frequency_Hz < 0
            or not _finite(peak_W) or not _finite(incident_W) or not 0 < peak_W <= incident_W
            or not _finite(residual_limit) or residual_limit <= 0
            or not _finite(condition_limit) or condition_limit < 1
            or not all(_finite(s["capacity_J_m3K"]) and s["capacity_J_m3K"] > 0 for s in (thermal, film))):
        raise ValueError("check harmonic drive, steps, capacities and conditioning limit")
    dc = shoot(pump=pump, thermal=thermal, bath_K=bath_K, incident_W=incident_W,
               steps=steady_steps, residual_limit=steady_limit)
    if dc["status"] != "computed":
        return dict(status=dc["status"], stage="steady")
    omega = 2*np.pi*frequency_Hz
    d, area = film["thickness_m"], thermal["area_m2"]
    resistance = d/(area*film["conductivity_W_mK"])
    capacity = d*area*film["capacity_J_m3K"]
    h, k = thermal["height_m"], thermal["conductivity_W_mK"]
    g = np.sqrt(1j*omega*thermal["capacity_J_m3K"]/k)
    impedance = (film["contact_m2K_W"]+(np.tanh(g*h)/g if omega else h)/k)/area
    b = 2*np.pi*pump["thickness_nm"]/pump["wavelength_nm"]
    r = dc["reflection"]
    lo, hi = pump["valid_K"]
    slope = complex(pump["dn_dK"], pump["dk_dK"])
    # Columns for real reflection, imaginary reflection, front
    # temperature and direct illumination, respectively.
    first, second, third, drive = np.eye(4, dtype=complex)
    y = np.array([first, second, b*second, -b*first, third, 0*third])
    base = np.array([1+r, 1j*b*(1-r), dc["top_K"]])
    ds0 = -2*(r.real*first+r.imag*second)

    def flux(base, y):
        e, v, _ = base
        er, ei, vr, vi, _, stored = y
        loss = 1-abs(r)**2-(e.conjugate()*v).imag/b
        ds = (er*v.imag+e.real*vi-ei*v.real-e.imag*vr)/b
        absorption = peak_W*loss*drive+incident_W*(ds0-ds)
        return loss, absorption, absorption-1j*omega*stored

    stages = []

    def rhs(base, y):
        e, v, t = base
        stages.append((t.real, y[4]))
        n = complex(*pump["n"])+slope*(min(hi, max(lo, t.real))-pump["reference_K"])
        z = -(b*n)**2
        dz = 0j if frozen else -2*b*b*n*slope*e
        er, ei, vr, vi, theta, _ = y
        loss, _, heat = flux(base, y)
        return (np.array([v, z*e, -resistance*incident_W*loss]),
                np.array([vr, vi, z.real*er-z.imag*ei+dz.real*theta,
                          z.imag*er+z.real*ei+dz.imag*theta, -resistance*heat, capacity*theta]))

    dx = 1./steps
    for _ in range(steps):
        k1, a = rhs(base, y)
        k2, c = rhs(base+dx*k1/2, y+dx*a/2)
        k3, f = rhs(base+dx*k2/2, y+dx*c/2)
        k4, j = rhs(base+dx*k3, y+dx*f)
        base += dx*(k1+2*k2+2*k3+k4)/6
        y += dx*(a+2*c+2*f+j)/6
    stages.append((base[2].real, y[4]))
    fraction, absorption, heat = flux(base, y)
    rear = b*pump["substrate_n"]
    equations = np.array([y[2]+rear*y[1], y[3]-rear*y[0], y[4]-impedance*heat])
    if not np.isfinite(equations).all():
        return dict(status="unresolved", stage="propagation")
    matrix = equations[:, :3]
    condition = float(np.linalg.cond(matrix))
    if not np.isfinite(condition) or condition > condition_limit:
        return dict(status="unresolved", stage="conditioning", condition=condition)
    weights = np.r_[np.linalg.solve(matrix, -equations[:, 3]), 1.]
    residual = float(max(abs(equations @ weights)))
    # Also expose closure of the re-integrated DC trajectory. The
    # dynamic boundary residual alone cannot test the DC step size.
    info = dict(condition=condition, residual=residual,
                steady_power_defect_W=float(abs(incident_W*fraction-dc["absorbed_W"])),
                steady_field_defect=float(abs(base[1]-1j*rear*base[0])))
    if not np.isfinite(residual) or residual > residual_limit:
        return dict(info, status="unresolved", stage="boundary")
    temperatures, amplitudes = map(np.asarray, zip(*stages))
    peak = abs(amplitudes @ weights)
    if (not np.isfinite(peak).all() or not np.isfinite(temperatures).all()
            or min(temperatures-peak) < lo or max(temperatures+peak) > hi):
        return dict(info, status="unresolved_range", stage="harmonic")
    return dict(info, status="computed", top_K=weights[2], absorbed_W=absorption @ weights,
                support_W=heat @ weights)
