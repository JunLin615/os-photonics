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
