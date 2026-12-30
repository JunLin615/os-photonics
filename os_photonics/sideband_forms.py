"""Real coherent weights for paired axial winding increments in vacuum."""
import numpy as np
from .cylindrical_recoil import amplitudes


def forms(*, sources, wavelength_nm, irradiance_W_m2, direction, winding, nodes, cutoff):
    """Return four phase quadratures of real quadratic forms on source weights.

    Every source is a triple of arrays (sites_nm, forward_nm3, reverse_nm3)
    in a common Cartesian frame, shape (sites, 3). Supply complex dipole
    differences for each arm, already background-subtracted, per unit field.
    The convention and hypotheses of winding_increment(paired=True) apply.
    Axes are phase, observable (axial N, axial N m, net W, sidebands W),
    source and source. Only noncentral increments are included.
    """
    if (type(winding) is not int or abs(winding) < 3 or type(cutoff) is not int
            or cutoff <= abs(winding) or not 0 < irradiance_W_m2 < np.inf):
        raise ValueError("require positive irradiance and 3 <= |winding| < cutoff")
    arms = []
    for points, forward, reverse in sources:
        if np.iscomplexobj(points):
            raise ValueError("expected real locations")
        r = np.asarray(points, float)
        p = np.asarray([forward, reverse], complex)
        if (r.ndim != 2 or r.shape[1] != 3 or not len(r) or p.shape != (2,)+r.shape
                or not np.isfinite(p).all()):
            raise ValueError("expected two dipole arrays matching nonempty sites")
        pair = []
        for arm in p:
            data = [dict(center_nm=site, moment_nm3=np.column_stack((a.real, a.imag)))
                    for site, a in zip(r, arm)]
            m, mu, weights, field = amplitudes(moments=data, wavelength_nm=wavelength_nm,
                                              direction=direction, nodes=nodes, cutoff=cutoff)
            # Signed multiples of winding plus either incident spin.
            keep = ((abs(m) != 1) & (((m-1) % winding == 0) | ((m+1) % winding == 0)))
            pair.append(field[:, keep])
        arms.append(pair)
    if not arms:
        raise ValueError("need at least one source")
    forward, reverse = np.moveaxis(np.array(arms), 1, 0)
    light = 299792458
    omega = 2*np.pi*light*1e9/wavelength_nm
    measure = weights[:, None, None]*irradiance_W_m2*1e-18
    result = []
    for phase in (1, 1j, -1, -1j):
        field = forward+phase*reverse

        def gram(factor):
            weighted = (field*measure*factor).reshape(len(arms), -1)
            matrix = (weighted@field.reshape(len(arms), -1).conj().T).real
            return .5*(matrix+matrix.T)

        power = gram(1.)
        result.append([gram(-mu[:, None, None]/light),
                       gram(-m[keep][None, :, None]/omega), -power, power])
    if not np.isfinite(result).all():
        raise ArithmeticError("nonfinite radiation forms")
    return np.array(result)
