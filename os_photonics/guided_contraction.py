"""All-phase log norm estimates for a fixed periodic Galerkin generator."""
from .guided_galerkin import _prepare


def _variation(pump, d, temperature, width, power, swing):
    """Entrywise variation of the local source derivative in W/K."""
    import numpy as np
    b = 2*np.pi*pump["thickness_nm"]/pump["wavelength_nm"]
    slope = complex(pump["dn_dK"], pump["dk_dK"])
    n = complex(*pump["n"])+slope*(temperature-pump["reference_K"])
    dn = abs(slope)*width
    eps = n*n
    de = dn*(2*abs(n)+dn)
    derivative = 2*n*slope
    dd = 2*abs(slope)*dn
    eye = np.eye(len(d))
    wave = d @ d+(b*b*eps)[:, :, None]*eye
    wave[:, 0] = d[0]
    wave[:, 0, 0] += 1j*b
    wave[:, -1] = d[-1]
    wave[:, -1, -1] -= 1j*b*pump["substrate_n"]
    inverse = np.linalg.inv(wave)
    field = abs(inverse[:, :, 0]*(2j*b))
    kernel = b*b*abs(inverse)
    kernel[:, :, [0, -1]] = 0.
    perturb = kernel*de[:, None, :]
    if np.max(perturb.sum(axis=2)) >= 1.:
        return None
    resolvent = np.linalg.inv(eye-perturb)
    def apply(a, x):
        return (a @ x[..., None])[..., 0]

    df = apply(resolvent, apply(perturb, field))
    response = kernel*(abs(derivative)*field)[:, None, :]
    source = dd*field+(abs(derivative)+dd)*df
    dr = resolvent @ (perturb @ response+kernel*source[:, None, :])
    # Variation of Im(eps_T)|E|² + 2 Im(eps) Re(conj(E) E_T).
    direct = abs(derivative.imag)*field**2
    delta_direct = dd*(field+df)**2+abs(derivative.imag)*df*(2*field+df)
    cross = abs(eps.imag)*field
    delta_cross = de*(field+df)+abs(eps.imag)*df
    nominal = direct[:, :, None]*eye+2*cross[:, :, None]*response
    change = delta_direct[:, :, None]*eye+2*(delta_cross[:, :, None]*(response+dr)+cross[:, :, None]*dr)
    return b*(swing[:, None, None]*nominal+(abs(power)+swing)[:, None, None]*change)


def _nodal_bound(base, mid, segments, settings, error_K=0.):
    import numpy as np
    angle = 2*np.pi*mid
    gain = abs(settings.get("multiplier", 1.))
    rise = base["rise"]
    j = np.arange(1, len(rise))
    temperature = settings["bath_K"]+rise[0].real+2*(np.exp(1j*np.outer(angle, j)) @ rise[1:]).real
    width = 2*(np.minimum(2., j*np.pi/segments) @ abs(rise[1:]))
    width = np.broadcast_to(width+error_K, temperature.shape)
    power = settings["incident_W"]+settings["peak_W"]*np.cos(angle)
    swing = settings["peak_W"]*(abs(np.sin(angle))*np.pi/segments+.5*(np.pi/segments)**2)
    delta = _variation(settings["pump"], base["d"], temperature, width, power, swing)
    if delta is None:
        return dict(status="unresolved_inverse")
    # For nodal perturbation v, bound |v^T diag(w) delta v|
    # by a sum of squares using 2 |v_i v_j| <= v_i² + v_j².
    weighted = gain*abs(base["quad"])[None, :, None]*delta
    diagonal = .5*(weighted.sum(axis=1)+weighted.sum(axis=2))
    return dict(status="computed", diagonal=diagonal, temperature=temperature, power=power,
                variation=delta)


def _segment_bounds(base, mid, segments, settings, error_K=0.):
    import numpy as np
    row = _nodal_bound(base, mid, segments, settings, error_K)
    if row["status"] != "computed":
        return row
    diagonal = row["diagonal"]
    basis = base["basis"]
    penalty = basis.T @ (diagonal[:, :, None]*basis)
    a = base["matrices"](mid)
    sym = .5*(a+a.transpose(0, 2, 1))
    center = np.linalg.eigvalsh(sym)[:, -1]
    upper = np.linalg.eigvalsh(sym+penalty)[:, -1]
    if not np.isfinite(upper).all():
        return dict(status="unresolved_numerical")
    return dict(status="computed", mid_per_s=center, upper_per_s=upper,
                generators=a, sym=sym, penalty=penalty)


def contraction(*, segments, **settings):
    """Bound log norm by phase segment, excluding rounding and omitted modes."""
    import numpy as np
    if type(segments) is not int or segments < 1:
        raise ValueError("need positive segment count")
    base = _prepare(**settings)
    if base["status"] != "computed":
        return dict(status=base["status"], stage="base")
    mid = (np.arange(segments)+.5)/segments
    row = _segment_bounds(base, mid, segments, settings)
    if row["status"] != "computed":
        return row
    upper = row["upper_per_s"]
    return dict(status="computed", mid_per_s=row["mid_per_s"], upper_per_s=upper,
                average_upper_per_s=float(upper.mean()), matrices=base["matrices"])
