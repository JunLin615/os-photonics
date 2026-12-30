"""Synthetic matched substitutions, preregistration #1110 comment 8224283298."""
import json
from functools import lru_cache
from math import sqrt, pi
from itertools import product

import numpy as np
from scipy.integrate import quad
from os_photonics import session
from os_photonics.cylindrical_recoil import circular_flux
from graded_projection import sample, K
from graded_spin import geometry, index, R, OMEGA
from radial_reference import reference

KEYS = ("axial_N", "torque_Nm", "net_W", "other_W")
CAP = np.array([3e-22, 1e-32, 3e-17, 1e-17])
SHIFT = np.array([1e-28, 1e-33, 1e-18, 1e-20])


@lru_cache(None)
def fraction(n, offsets):
    """Independent octant integration of the clipped cell in pitch units."""
    a, b, c = np.maximum(0, np.array(offsets)-.5)
    A, B, C = np.array(offsets)+.5
    radius2 = (n/2)**2

    def root(v):
        return sqrt(max(0., v))

    def integrate(f, lo, hi, cuts):
        if hi <= lo:
            return 0.
        return quad(f, lo, hi, points=[u for u in cuts if lo < u < hi],
                    epsabs=2e-12, epsrel=2e-12)[0]

    def area(x):
        q = radius2-x*x
        return integrate(lambda y: min(C, root(q-y*y))-c, b, min(B, root(q-c*c)),
                         [root(q-C*C)])

    cuts = [root(radius2-y*y-z*z) for y, z in product((b, B), (c, C))]
    return 2**offsets.count(0)*integrate(area, a, min(A, root(radius2-b*b-c*c)), cuts)


def independent(n, sites):
    v = np.array([fraction(n, tuple(sorted(abs(np.array(s["ijk"])-(n-1)/2))))
                  for s in sites])*(2*R/n)**3
    np.testing.assert_allclose(v.sum(), 4*pi*R**3/3, rtol=1e-11)
    return v


def continuum(d, order):
    ref = reference(532, R, d, order=order)
    heat = ref["absorption"]*1e-15
    return np.array([ref["force"], heat/OMEGA, heat, 0.])


def record(moments, frame, heat, ref):
    def flux(order):
        result = circular_flux(moments=moments, wavelength_nm=532, direction=frame[2],
                               transverse=frame[0], spin=1, counter=1j,
                               irradiance_W_m2=1000, nodes=order, cutoff=order)
        return np.array([result[key] for key in KEYS]), result

    y, result = flux(20)
    shift = y-flux(12)[0]
    return score(y, shift, result["power_W"], heat, ref)


def score(y, shift, modes, heat, ref):
    delta = y-ref
    absolute = abs(delta) <= CAP
    signs = np.where(np.minimum(abs(y[:2]), abs(ref[:2])) <= SHIFT[:2], 0,
                     np.sign(y[:2]*ref[:2]))
    resolved = bool(np.all(abs(shift) <= SHIFT))
    joint = resolved and absolute.all() and (signs == 1).all() and (
        abs(delta[:3]) <= .05*abs(ref[:3])).all()
    return dict(values=y.tolist(), residual=delta.tolist(), shift=shift.tolist(),
                heat_W=heat, mode_W=modes, absolute=absolute.tolist(),
                signs=signs.tolist(), resolved=resolved, joint=bool(joint))


def prepare(run, n, d, axis, transverse):
    z = np.array(axis)/np.linalg.norm(axis)
    x = np.array(transverse)/np.linalg.norm(transverse)
    frame = np.stack([x, np.cross(z, x), z])
    ref = continuum(d, 16)
    shift = ref-continuum(d, 12)
    if not np.all(abs(shift) <= SHIFT):
        raise ArithmeticError("unresolved continuum")
    case = geometry(n)
    case.update(direction=z.tolist(), polarization=(frame[:2].T/np.sqrt(2)).tolist())
    sphere = case["sphere"]

    def solve():
        out = run(case)["result"]
        if out["status"] != "converged":
            raise ArithmeticError(out["status"])
        return out

    sites = solve()["moments"]
    points = np.array([s["center_nm"] for s in sites])
    indices = [index(p, d) for p in points]
    sphere["site_indices"] = [dict(ijk=s["ijk"], n=v) for s, v in zip(sites, indices)]
    eps = np.array([complex(*v)**2 for v in indices])
    field = sample(points@frame.T, d)@frame
    u = np.array([s["material_volume_nm3"] for s in sites])

    return frame, ref, shift, sphere, solve, sites, points, eps, field, u


def trial(run, n, d, axis, transverse):
    frame, ref, shift, sphere, solve, sites, points, eps, field, u = prepare(
        run, n, d, axis, transverse)
    v = independent(n, sites)

    def project(vol):
        p = field*(vol*(eps-1)/(4*pi))[:, None]
        heat = K*1e-15*((vol*eps.imag)@np.sum(abs(field)**2, axis=1))
        moments = [dict(center_nm=r, moment_nm3=np.column_stack((a.real, a.imag)))
                   for r, a in zip(points, p)]
        return record(moments, frame, heat, ref)

    rows = dict(sampled=project(v), engine_fill=project(u))
    for key in ("raw", "corrected"):
        if key == "corrected":
            sphere.update(linear_correction=True, radial_correction=True,
                          harmonic_correction=True, cubic_correction=True)
        out = solve()
        solved = out["moments"]
        np.testing.assert_array_equal(points, [s["center_nm"] for s in solved])
        np.testing.assert_array_equal(u, [s["material_volume_nm3"] for s in solved])
        row = rows[key] = record(solved, frame, out["absorption_nm2"]*1e-15, ref)
        force, _, net, _ = row["values"]
        if abs(force-out["momentum"]["longitudinal_N"]) > SHIFT[0] or abs(
                net-row["heat_W"]) > SHIFT[2]:
            raise ArithmeticError("flux check failed")
    for key, row in rows.items():
        previous = dict(sampled=None, engine_fill="sampled").get(key, "engine_fill")
        base = ref if previous is None else rows[previous]["values"]
        row["increment"] = np.subtract(row["values"], base).tolist()
    return dict(n=n, d=d, axis=axis, keys=KEYS, ref=ref.tolist(), shift=shift.tolist(),
                fill_l1_nm3=float(abs(u-v).sum()), rows=rows)


if __name__ == "__main__":
    with session() as run:
        for axis, x in [([0, 0, 1], [1, 0, 0]), ([1, 1, 1], [1, -1, 0]),
                        ([1, 2, 3], [2, -1, 0])]:
            for n, d in product((6, 7, 8), (-.001, .001)):
                print(json.dumps(trial(run, n, d, axis, x), allow_nan=False), flush=True)
