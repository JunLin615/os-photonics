"""Temperature-sensitive absorption and harmonic feedback in a uniformly lit film."""
from .film_loads import _finite, _vector
from .guided_cap import cap_response
from .guided_patch import _transfer


def pump_jacobian(*, temperature_K, valid_K, reference_K, wavelength_nm, thickness_nm,
                  substrate_n, n, dn_dK, dk_dK):
    """Normal vacuum incidence, fixed thickness, uniform cells ordered from vacuum.

    Return absorbed fractions and their derivatives per kelvin. A column
    differentiates all absorption fractions with respect to one cell.
    """
    import numpy as np

    temp = np.asarray(temperature_K)
    if (temp.ndim != 1 or not temp.size or temp.dtype.kind not in "fiu" or not np.isfinite(temp).all()
            or not _vector(valid_K, 2) or not 0 < valid_K[0] <= temp.min() <= temp.max() <= valid_K[1]
            or not _finite(reference_K) or not valid_K[0] <= reference_K <= valid_K[1]
            or not _vector(n, 2) or not all(map(_finite, (dn_dK, dk_dK)))
            or not all(_finite(v) and v > 0 for v in (thickness_nm, wavelength_nm, substrate_n))
            or any(n[0]+dn_dK*(t-reference_K) <= 0 or n[1]+dk_dK*(t-reference_K) <= 0
                   for t in valid_K)):
        raise ValueError("need a passive absorbing layer throughout the stated material range")
    count = len(temp)
    slope = complex(dn_dK, dk_dK)
    indices = np.r_[1., complex(*n)+slope*(temp-reference_K), substrate_n]
    derivative = np.pad(np.eye(count)*slope, ((1, 1), (0, 0)))
    l, r = indices[:-1], indices[1:]
    interface = (l-r)/(l+r)
    di = 2*(r[:, None]*derivative[:-1]-l[:, None]*derivative[1:])/(l+r)[:, None]**2
    step = 2j*np.pi*thickness_nm/(wavelength_nm*count)
    phase = np.exp(step*indices[1:-1])
    dp = step*phase[:, None]*derivative[1:-1]
    # Effective reflection from the right and transmission across the
    # left interface, always referencing forward waves at their origins.
    ratios = []
    refl, dr = 0., np.zeros(count, complex)
    for j in reversed(range(count+1)):
        f = interface[j]
        den = 1+f*refl
        trans = (1+f)/den
        dt = (di[j]-trans*(di[j]*refl+f*dr))/den
        if j < count:
            ratios.append((trans, dt, refl, dr))
        dr = (di[j]*(1-refl**2)+dr*(1-f**2))/den**2
        refl = (f+refl)/den
        if j:
            p = phase[j-1]
            dr = dr*p*p+2*refl*p*dp[j-1]
            refl *= p*p

    amplitude, da = 1., np.zeros(count, complex)
    flux, gradients = [], []
    for j, (t, dt, b, db) in enumerate(reversed(ratios)):
        da = da*t+amplitude*dt
        amplitude *= t
        electric = amplitude*(1+b)
        de = da*(1+b)+amplitude*db
        magnetic = amplitude*indices[j+1]*(1-b)
        dh = (da*indices[j+1]+amplitude*derivative[j+1])*(1-b)-amplitude*indices[j+1]*db
        flux.append((electric*magnetic.conjugate()).real)
        gradients.append((de*magnetic.conjugate()+electric*dh.conj()).real)
        da = da*phase[j]+amplitude*dp[j]
        amplitude *= phase[j]
    t = 1+interface[-1]
    da = da*t+amplitude*di[-1]
    amplitude *= t
    flux.append(substrate_n*abs(amplitude)**2)
    gradients.append(2*substrate_n*(amplitude.conjugate()*da).real)
    loss = -np.diff(flux)
    jac = -np.diff(gradients, axis=0)
    if (not np.isfinite(jac).all() or not np.isfinite(loss).all() or min(loss) <= 0
            or abs(1-abs(refl)**2-flux[0]) > 1e-10):
        raise ValueError("unresolved optical absorption or flux balance")
    return loss, jac


def thermal_matrix(*, area_m2, height_m, conductivity_W_mK, capacity_J_m3K,
                   cap, count, frequency_Hz):
    """Temperature rises per watt and fractions reaching the support."""
    return port_matrix(area_m2=area_m2, height_m=height_m, conductivity_W_mK=conductivity_W_mK,
                       capacity_J_m3K=capacity_J_m3K, cap=cap, count=count,
                       frequency_Hz=frequency_Hz, support_K_W=None)


def port_matrix(*, area_m2, height_m, conductivity_W_mK, capacity_J_m3K,
                cap, count, frequency_Hz, support_K_W):
    """Temperature rises per watt and fractions reaching the support.

    Optional support_K_W replaces only the bare support front impedance,
    excluding the coating contact. Use exp(+i Omega t).
    """
    import numpy as np

    if (not all(_finite(v) and v > 0 for v in (area_m2, height_m, conductivity_W_mK, capacity_J_m3K))
            or type(count) is not int or count <= 0 or not _finite(frequency_Hz) or frequency_Hz < 0
            or set(cap) != {"thickness_m", "conductivity_W_mK", "capacity_J_m3K", "contact_m2K_W"}):
        raise ValueError("need a homogeneous cap, support and frequency")
    omega = 2*float(np.pi)*frequency_Hz
    a = height_m*np.sqrt(1j*omega*capacity_J_m3K/conductivity_W_mK)
    means, top, ratio = [], [], []
    for row in np.eye(count):
        r = cap_response(**cap, support_resistance=height_m/conductivity_W_mK,
                         support_argument=a, omega=omega, lateral_per_m2=0.,
                         source_fractions=row.tolist(), slices=count)
        means.append(list(r["slices_m2K_W"]))
        top.append(r["top_m2K_W"])
        ratio.append(r["flux_ratio"])
    g, surface, flux = np.array(means).T/area_m2, np.array(top)/area_m2, np.array(ratio)
    if support_K_W is None:
        return g, surface, flux
    z = np.asarray(support_K_W)
    if (z.ndim or z.dtype.kind not in "fiuc" or not np.isfinite(z) or z.real < 0 or z.imag > 0
            or (frequency_Hz == 0 and z.imag != 0)):
        raise ValueError("need a passive diffusive support impedance in K/W")
    from .guided_cap import tanhc
    k = cap["conductivity_W_mK"]
    b = cap["thickness_m"]*np.sqrt(1j*omega*cap["capacity_J_m3K"]/k)
    film = 1j*omega*cap["capacity_J_m3K"]*cap["thickness_m"]*tanhc(b)
    old = height_m/conductivity_W_mK*tanhc(a)
    delta = z*area_m2-old
    base = old+cap["contact_m2K_W"]
    # Imposed extra interface temperature changes every cell according
    # to its reciprocal flux fraction. Close the film admittance loop.
    den = 1+delta*film/(1+base*film)
    top_flux = 2*np.exp(-b)/((1+np.exp(-2*b))*(1+base*film))
    correction = (delta/area_m2)*flux/den
    result = g+np.outer(flux, correction), surface+top_flux*correction, flux/den
    if not all(np.isfinite(item).all() for item in result):
        raise ValueError("nonfinite support update")
    return result


def operating_point(*, pump, thermal, incident_W, bath_K, tolerance_K, steps):
    """Find a local steady state by fixed point iteration from the bath."""
    import numpy as np

    if (not _finite(incident_W) or incident_W <= 0 or not _finite(tolerance_K) or tolerance_K <= 0
            or type(steps) is not int or steps < 1 or not _finite(bath_K)
            or not pump["valid_K"][0] <= bath_K <= pump["valid_K"][1]
            or not np.isclose(pump["thickness_nm"]*1e-9, thermal["cap"]["thickness_m"], rtol=1e-12, atol=0)):
        raise ValueError("check drive, bath, film thickness and iteration settings")
    g, top, _ = thermal_matrix(**thermal, frequency_Hz=0.)
    t = np.full(len(g), float(bath_K))
    for i in range(steps):
        loss, j = pump_jacobian(**pump, temperature_K=t)
        updated = bath_K+g.real @ (incident_W*loss)
        peak = bath_K+top.real @ (incident_W*loss)
        change = max(abs(updated-t))
        row = dict(steps=i+1, temperature_K=t, top_K=float(peak), residual_K=float(change),
                   fractions=loss, jacobian_K_inv=j)
        if change <= tolerance_K:
            bound = float(max(abs(np.linalg.eigvals(incident_W*g.real @ abs(j)))))
            if peak > pump["valid_K"][1]:
                return dict(row, status="out_of_range")
            return dict(row, loop_bound=bound, status="local" if bound < 1 else "unresolved_stability")
        if updated.max() > pump["valid_K"][1] or updated.min() < pump["valid_K"][0]:
            return dict(row, status="unresolved_range")
        t = updated
    return dict(row, status="unresolved")


def harmonic(*, thermal, frequency_Hz, incident_W, peak_W, fractions, jacobian_K_inv,
             E_Pa, nu, density_kg_m3, mass_per_s, alpha_per_K):
    """Local complex heat, temperature and reflected support path per given drive."""
    import numpy as np

    g, top, ratio = thermal_matrix(**thermal, frequency_Hz=frequency_Hz)
    loss, j = np.asarray(fractions), np.asarray(jacobian_K_inv)
    if (loss.shape != (len(g),) or j.shape != g.shape or loss.dtype.kind not in "fiu"
            or j.dtype.kind not in "fiu" or not np.isfinite(loss).all() or not np.isfinite(j).all()
            or min(loss) < 0 or loss.sum() > 1 or not all(map(_finite, (
                incident_W, peak_W, E_Pa, nu, density_kg_m3, mass_per_s, alpha_per_K)))
            or incident_W < abs(peak_W) or min(E_Pa, density_kg_m3) <= 0
            or not -1 < nu < .5 or mass_per_s < 0):
        raise ValueError("check drive, film response and mechanical constants")
    factor = _support_factor(thermal, frequency_Hz, E_Pa, nu, density_kg_m3, mass_per_s, alpha_per_K)
    op = np.eye(len(g))-incident_W*j @ g
    if np.linalg.cond(op) > 1e12:
        raise ValueError("unresolved optical heating pole")
    power = np.linalg.solve(op, peak_W*loss)
    opd = factor*(ratio @ power)
    if not np.isfinite([*power, *(g @ power), top @ power, opd]).all():
        raise ValueError("nonfinite feedback response")
    return dict(power_W=power, temperature_K=g @ power, top_K=top @ power, opd_m=opd)


def _support_factor(thermal, frequency_Hz, E_Pa, nu, density_kg_m3, mass_per_s, alpha_per_K):
    import numpy as np

    h, k = thermal["height_m"], thermal["conductivity_W_mK"]
    w = 2*np.pi*frequency_Hz
    axial = E_Pa*(1-nu)/((1+nu)*(1-2*nu))
    a = h*np.sqrt(1j*w*thermal["capacity_J_m3K"]/k)
    b = h*np.sqrt(density_kg_m3*(-w*w+1j*w*mass_per_s)/axial)
    if abs(1+np.exp(-2*b)) < 1e-12:
        raise ValueError("unresolved mechanical pole")
    transfer = _transfer(np.array([a]), np.array([b]))[0][0]
    return -2*h*h*alpha_per_K*(1+nu)/((1-nu)*k*thermal["area_m2"])*transfer
