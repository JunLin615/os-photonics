"""Full outgoing multipoles from sparse dielectric perturbations plus uniform sphere."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from .winding_green import spectrum, _basis, _waves, _det


def series(*, wavelength_nm, radius_nm, core, counter, spin, harmonics, order,
           radial, polar, degrees, irradiance_W_m2):
    """Return complete U,V perturbation arrays in nm including the background."""
    if not 0 < irradiance_W_m2 < np.inf:
        raise ValueError("expected positive finite forward irradiance")
    u, w = leggauss(polar)
    w *= 2*np.pi
    args = dict(wavelength_nm=wavelength_nm, radius_nm=radius_nm, spin=spin,
                counter=counter, order=order)
    fields = spectrum(**args, core=core, harmonics=harmonics, radial=radial, polar=polar,
                      degrees=degrees, cosines=u)["far_terms_nm"]
    terms = np.zeros((degrees+1, 2, order*(order+2)), complex)
    k = 2*np.pi/wavelength_nm
    t = k*radius_nm
    l = np.arange(1, order+1)
    _, grad, curl = _basis(l, spin, u)
    # Project the analytic incident field at r=R. Match the full exterior
    # state to one regular interior wave for each polarization.
    forward = t*np.exp(1j*t*u)/np.sqrt(2)
    backward = counter*forward.conj()
    pol = np.column_stack([u, 1j*spin*np.ones_like(u)])
    e = pol*(forward+backward)[:, None]
    h = -1j*spin*pol*(forward-backward)[:, None]

    def project(v, axis):
        return np.einsum("uc,luc,u->l", v, axis.conj(), w)

    for i, (axis_e, axis_h) in enumerate(((grad, curl), (curl, grad))):
        incident = np.column_stack([project(e, axis_e), project(h, axis_h)])
        left = _waves(l, np.array([t]), core, bool(i))[0][0]
        j, y = _waves(l, np.array([t]), 1., bool(i))
        outward = (j+1j*y)[0]
        scattered = -_det(left, incident)/_det(left, outward)
        terms[0, i, l*l+l+spin-1] = scattered*(-1j)**(l+1)/k
    for degree, row in enumerate(fields, 1):
        for m, field in row.items():
            orders = np.arange(max(1, abs(m)), order+1)
            _, a, b = _basis(orders, m, u)
            for i, axis in enumerate((a, b)):
                terms[degree, i, orders*orders+orders+m-1] = project(field, axis)
    if not np.isfinite(terms).all():
        raise ArithmeticError("unresolved outgoing multipoles")
    return dict(**args, terms_nm=terms, irradiance_W_m2=irradiance_W_m2)


def radiation(*, expansion, degree):
    """Build a vector_shell.surface_stress input and scattering powers by m."""
    terms = expansion["terms_nm"]
    if type(degree) is not int or not 0 <= degree < len(terms):
        raise ValueError("invalid expansion degree")
    order = expansion["order"]
    m = np.concatenate([np.arange(-l, l+1) for l in range(1, order+1)])
    u, v = terms[:degree+1].sum(axis=0)
    scale = expansion["irradiance_W_m2"]*1e-18
    power = scale*np.bincount(m+order, weights=abs(u)**2+abs(v)**2)
    base = {key: val for key, val in expansion.items() if key != "terms_nm"}
    return dict(radiation=dict(base, U_nm=u, V_nm=v), power_W=power, m=np.arange(-order, order+1))


def export(*, expansion, source, nominal, contrasts):
    """Convert a full Green expansion to a shell-pair-1 receiver table.

    Caller must check material validity at every listed contrast.
    """
    from .shell_table import export as reduce
    from .vector_shell import _angular

    order = expansion["order"]
    polar, azimuth = 2*order+4, 4*order+9
    rays, w, l, _, _, _, basis, phi = _angular(order, polar, azimuth)
    k = 2*np.pi/expansion["wavelength_nm"]
    t = k*expansion["radius_nm"]
    spin = expansion["spin"]

    def incident(sign):
        e = t*np.exp(1j*(sign*t*rays[:, 2]+spin*phi))/np.sqrt(2)
        tang = (np.r_[e*rays[:, 2], e*1j*spin]*np.tile(w, 2))@basis.conj().T
        return np.column_stack(np.split(tang, 2)+np.split(-1j*spin*sign*tang, 2))

    plus, minus = incident(1), expansion["counter"]*incident(-1)
    drive = plus+minus
    weighted = [np.zeros_like(drive), np.zeros_like(drive), plus-minus]
    u, v = expansion["terms_nm"].transpose(1, 0, 2)
    scale = (-1j)**(l+1)/k
    parts = []
    for i, channel in enumerate((u, v)):
        j, y = _waves(l, np.array([t]), 1., bool(i))
        if not i:
            unit = (j+1j*y)[0, :, 1]
        parts.append((channel/scale)[..., None]*(j+1j*y))
    tm, te = parts
    boundary = np.stack([tm[..., 0], te[..., 0], te[..., 1], tm[..., 1]], axis=-1)
    data = {key: value for key, value in expansion.items() if key != "terms_nm"}
    data.update(polar=polar, azimuth=azimuth, drive=drive, weighted=weighted,
                boundaries=boundary, far=scale/unit)
    return reduce(series=data, source=source, nominal=nominal, contrasts=contrasts)
