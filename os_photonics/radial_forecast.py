"""Synthetic polynomial response for a half-core sphere, no reference inputs."""
import json
import sys


def predict(*, radius_nm, wavelength_nm, mean_index, gradients, counter, spin,
            irradiance_W_m2, angles_deg, nodes=None):
    """Return two polynomial levels and independent fluxes from expanded amplitudes."""
    try:
        import numpy as np
        from .spherical_layers import standing
        from .symmetric_response import terms
    except ModuleNotFoundError as exc:
        if exc.name != "numpy":
            raise
        return dict(status="missing_dependency", package=exc.name, rows=[])
    n = complex(*mean_index) if len(mean_index) == 2 else None
    rev = complex(*counter) if len(counter) == 2 else None
    angles = np.asarray(angles_deg, float)
    ds = np.asarray(gradients, float)
    if (n is None or rev is None or not np.isfinite(rev) or not np.isfinite(n)
            or ds.ndim != 1 or not ds.size or not np.all(abs(ds) <= .1)
            or angles.ndim != 1 or not angles.size or not np.all((0 <= angles) & (angles <= 180))
            or not 0 < wavelength_nm < np.inf or not 0 < radius_nm < np.inf
            or not 0 < irradiance_W_m2 < np.inf or spin not in (-1, 1)):
        raise ValueError("expected finite drive, indices, angles and |gradient| <= 0.1")
    k = 2*np.pi/wavelength_nm
    if nodes is not None and (type(nodes) is not int or nodes not in (3, 5, 9)):
        raise ValueError("use 3, 5 or 9 interpolation nodes")
    extent = .002 if nodes is None else .1
    endpoints = n+np.outer(np.r_[ds, -extent, extent], [-17/32, 15/32])
    if (not .5 <= k*radius_nm <= 3 or n.imag < 0 or np.min(endpoints.real) < 1
            or k*radius_nm*np.max(abs(endpoints)) > 4):
        raise ValueError("require passive n, Re n >= 1, kR in [.5,3] and kR |n| <= 4")
    factor = irradiance_W_m2*1e-18*np.pi/k**2
    rows = [dict(d=d, levels=[]) for d in ds.tolist()]
    models = []
    for layers, order, h in ((64, 12, .001), (128, 16, .00025)):
        mu, w = np.polynomial.legendre.leggauss(2*order)
        grid = np.r_[0, 180, np.rad2deg(np.arccos(mu)), angles]

        def sample(d):
            def solve(count):
                profile = np.r_[0., (np.arange(count)+.5)/count]-17/32
                out = standing(wavelength_nm=wavelength_nm, radii_nm=radius_nm*np.linspace(.5, 1, count+1),
                               indices=n+d*profile, order=order, nodes=len(mu), angles_deg=grid,
                               counter=rev, spin=spin, irradiance_W_m2=irradiance_W_m2)
                s = out["amplitude"]
                return np.r_[out["axial_N"], out["torque_Nm"], out["net_W"], 0.,
                             np.stack([s.real, s.imag], axis=2).ravel()]
            return (4*solve(2*layers)-solve(layers))/3

        if nodes is None:
            base = sample(0.)
            inner = [sample(-h), sample(h)]
            outer = [sample(-2*h), sample(2*h)]
        else:
            x = np.cos(np.linspace(0., np.pi, nodes))
            x[nodes//2] = 0.
            basis = np.polynomial.chebyshev.chebvander
            coef = np.linalg.solve(basis(x, nodes-1), np.array([sample(.1*t) for t in x]))
            models.append(dict(order=order, coefficients=coef[:, :4].tolist()))
        for row in rows:
            if nodes is None:
                contributions = terms(value=base, inner=inner, outer=outer, step=h, offset=row["d"])
            else:
                contributions = basis([row["d"]/.1], nodes-1).T*coef
            y = contributions.sum(axis=0)
            a = y[4:].reshape(-1, 2, 2)
            field = a@np.array([1, 1j])
            ext = 4*factor*(field[:2, 0]*[1, rev.conjugate()]).real
            density = factor*w*np.sum(abs(field[2:2+len(mu)])**2, axis=1)
            net = ext.sum()-density.sum()
            flux = [(ext[0]-ext[1]-mu@density)/299792458, spin*net/(k*299792458e9), net, 0.]
            if not np.isfinite(y).all() or not np.isfinite(flux).all():
                raise ArithmeticError("nonfinite prediction")
            settings = dict(step=h) if nodes is None else dict(nodes=nodes, samples=(.1*x).tolist())
            row["levels"].append(dict(order=order, layers=layers, **settings,
                                      terms=contributions[:, :4].tolist(), values=y[:4].tolist(),
                                      amplitude=a[-len(angles):].tolist(), from_field=flux,
                                      closure=(flux-y[:4]).tolist()))
    return dict(status="computed", keys=["axial_N", "torque_Nm", "net_W", "other_W"],
                angles_deg=angles.tolist(), rows=rows, **(dict(models=models) if models else {}))


if __name__ == "__main__":
    json.dump(predict(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
