"""Matched spherical receiver increments for a synthetic half-core index ramp."""
import json
import sys

from . import session

KEYS = ("axial_N", "torque_Nm", "net_W", "other_W")


def assess(values, target, *, resolution, caps, relative, components=()):
    """Compare two-level estimates. Only the final channel has zero reference."""
    import numpy as np
    shift, limit = (np.asarray([b[k] for k in KEYS], float) for b in (resolution, caps))
    arrays = np.asarray([values, target, *components], float)
    if (arrays.shape[1:] != (2, 4) or not np.isfinite(arrays).all()
            or not np.all(arrays[1, :, 3] == 0) or not np.all(arrays[0, :, 3] >= 0)
            or not 0 <= relative < np.inf or shift.shape != (4,) or limit.shape != (4,)
            or not np.all(np.isfinite([shift, limit])) or np.any(shift < 0) or np.any(limit < 0)):
        raise ValueError("expected finite two-level fluxes and nonnegative scalar limits")
    delta = np.max(abs(arrays[:, 0]-arrays[:, 1]), axis=0)
    ref, pred = arrays[1, 1], arrays[0, 1]
    err = pred-ref
    valid = delta <= shift
    valid[:3] &= np.minimum(abs(ref[:3]), abs(pred[:3])) > shift[:3]
    same = np.sign(ref[:3]) == np.sign(pred[:3])
    passed = valid & (abs(err) <= limit)
    passed[:3] &= same & (abs(err[:3]) <= relative*abs(ref[:3]))
    return dict(values=arrays[0].tolist(), shift=delta.tolist(), error=err.tolist(),
                resolved=valid.tolist(), same_sign=[bool(s) if ok else None
                                                    for s, ok in zip(same, valid[:3])],
                passed=passed.tolist(), joint=bool(all(passed)))


def compare(*, radius_nm, wavelength_nm, diameter_cells, axis, transverse, gradients,
            sampling, targets, resolution, caps, relative):
    """Synthetic vacuum comparison with caller-supplied reference pairs in KEYS order."""
    try:
        import numpy as np
        from .cylindrical_recoil import circular_flux
        from .radial_sampling import directions
    except ModuleNotFoundError as exc:
        if exc.name not in ("numpy", "scipy"):
            raise
        return dict(status="missing_dependency", package=exc.name, rows=[])
    if (sampling not in ("point", "shell", "matched") or not gradients
            or len(gradients) != len(targets) or not all(abs(d) <= .1 for d in gradients)
            or not 0 < wavelength_nm < np.inf or not 0 < radius_nm < np.inf):
        raise ValueError("expected matched gradient and reference lists and positive dimensions")
    z, x = np.asarray(axis, float), np.asarray(transverse, float)
    if any(t.shape != (3,) or not 0 < np.linalg.norm(t) < np.inf for t in (x, z)):
        raise ValueError("expected nonzero real frame triples")
    z, x = z/np.linalg.norm(z), x/np.linalg.norm(x)
    if abs(x@z) > 1e-12:
        raise ValueError("expected orthogonal axes")
    omega = 2*np.pi*299792458e9/wavelength_nm
    pol = np.column_stack([x, np.cross(z, x)])/np.sqrt(2)
    light = dict(wavelength_nm=wavelength_nm, force_irradiance_W_m2=1000,
                 counter=dict(amplitude=[0, 1]))
    sphere = dict(radius_nm=radius_nm, diameter_cells=diameter_cells, match_sixth=True,
                  n=[1.5, .01], linear_correction=True, radial_correction=True,
                  harmonic_correction=True, cubic_correction=True)
    orders = (12, 16)

    def solve():
        out = worker(dict(task="voxeliter", sphere=sphere, direction=z.tolist(),
                          polarization=pol.tolist(), max_cells=512, pair_cache_bytes=1048576,
                          rtol=1e-12, **light))["result"]
        if out["status"] != "converged":
            raise ArithmeticError(out["status"])
        return out["moments"]

    def voxel(sites):
        rows = []
        for l in orders:
            f = circular_flux(moments=sites, wavelength_nm=wavelength_nm, direction=z, transverse=x,
                              spin=1, counter=1j, irradiance_W_m2=1000, nodes=l, cutoff=l)
            rows.append([f[k] for k in KEYS])
        return np.array(rows)

    def mie(l):
        out = worker(dict(task="mie", radius_nm=radius_nm, n=sphere["n"], max_order=l,
                          **light))["result"]["standing"]
        power = out["absorption_nm2"]*1e-15
        return [out["longitudinal_N"], power/omega, power, 0.]

    with session() as worker:
        sites = solve()
        points = [s["center_nm"] for s in sites]
        volumes = [s["material_volume_nm3"] for s in sites]
        profile = directions(sites_nm=points, volumes_nm3=volumes, radius_nm=radius_nm)[sampling]
        if profile is None:
            return dict(status="unresolved_sampling", sampling=sampling, rows=[])
        uniform = voxel(sites)
        base = np.array([mie(l) for l in orders])
        budgets = dict(resolution=resolution, caps=caps, relative=relative)
        rows = []
        for d, target in zip(gradients, targets):
            sphere["site_indices"] = [dict(ijk=s["ijk"], n=[1.5+d*p, .01])
                                      for s, p in zip(sites, profile.tolist())]
            direct = voxel(solve())
            estimate = base+(direct-uniform)
            estimate[:, 3] = direct[:, 3]
            rows.append(dict(d=d, target=np.asarray(target).tolist(),
                             direct=assess(direct, target, **budgets),
                             increment=assess(estimate, target, components=(uniform, direct, base),
                                              **budgets)))
    return dict(status="computed", sampling=sampling, keys=KEYS, orders=orders,
                mie=base.tolist(), uniform=uniform.tolist(), rows=rows)


if __name__ == "__main__":
    json.dump(compare(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
