"""Polarize axial momentum flux differences along a path of field replacements."""
from itertools import combinations
import numpy as np


def decompose(*, m, mu, weights, spin, wavelength_nm, irradiance_W_m2, states):
    """Ordered mapping of names to (forward/back extinction W, tangent field nm).

    Each state uses identical azimuthal origin, phase, incident beams and
    solid-angle weights. Field axes are polar node, signed m, theta/phi.
    """
    modes, u, w = np.asarray(m), np.asarray(mu, float), np.asarray(weights, float)
    if (modes.ndim != 1 or modes.dtype.kind not in "iu" or len(np.unique(modes)) != len(modes)
            or not len(modes) or spin not in (-1, 1) or u.ndim != 1 or not len(u)
            or w.shape != u.shape or not np.all(abs(u) <= 1) or not np.all(w > 0)
            or not np.isfinite(w).all() or not 0 < wavelength_nm < np.inf
            or not 0 < irradiance_W_m2 < np.inf or len(states) < 2):
        raise ValueError("invalid flux grid or illumination")
    ext = np.asarray([x for x, _ in states.values()], float)
    f = np.asarray([x for _, x in states.values()], complex)
    if (ext.shape != (len(states), 2) or f.shape != (len(states), len(u), len(modes), 2)
            or not np.isfinite(ext).all() or not np.isfinite(f).all()):
        raise ValueError("invalid extinction or field arrays")
    c = 299792458
    omega = 2*np.pi*c*1e9/wavelength_nm

    def linear(e):
        return np.array([(e[0]-e[1])/c, spin*e.sum()/omega, e.sum(), 0.])

    def quadratic(a, b):
        density = np.sum((a.conj()*b).real, axis=2)*irradiance_W_m2*1e-18
        power = w@density
        return np.array([-((w*u)@density.sum(axis=1))/c, -(modes@power)/omega,
                         -power.sum(), power[modes != spin].sum()])

    delta = np.diff(f, axis=0)
    labels = list(states)[1:]
    rows = []
    for label, e, g in zip(labels, np.diff(ext, axis=0), delta):
        rows.append(dict(name=label, extinction=linear(e), interference=2*quadratic(f[0], g),
                         self_term=quadratic(g, g)))
    cross = [dict(pair=[labels[i], labels[j]], value=2*quadratic(delta[i], delta[j]))
             for i, j in combinations(range(len(labels)), 2)]
    values = np.stack([linear(e)+quadratic(g, g) for e, g in zip(ext, f)])
    parts = [r[k] for r in rows for k in ("extinction", "interference", "self_term")]
    parts.extend(r["value"] for r in cross)
    closure = values[-1]-values[0]-np.sum(parts, axis=0)
    if not np.isfinite(values).all() or not np.isfinite(closure).all():
        raise ArithmeticError("unresolved flux products")
    return dict(keys=["axial_N", "torque_Nm", "net_W", "other_W"], states=list(states),
                values=values, terms=rows, cross=cross, closure=closure)
