"""Matched finite differences from a homogeneous sphere. #1110 comment 8230637949."""
from itertools import product
import json

import numpy as np
from os_photonics import session
from os_photonics.cylindrical_recoil import circular_flux
from graded_spin import geometry
from radial_reference import reference

KEYS = ("axial_N", "torque_Nm", "net_W", "other_W")
SHIFT = np.array([1e-28, 1e-33, 1e-18, 1e-20])
CAP = np.array([3e-22, 1e-32, 3e-17, 1e-17])


def score(values, target, *components):
    delta = np.max([abs(v[0]-v[1]) for v in (values, target, *components)], axis=0)
    ref, pred = target[-1], values[-1]
    err = pred-ref
    valid = delta <= SHIFT
    valid[:3] &= np.minimum(abs(ref[:3]), abs(pred[:3])) > SHIFT[:3]
    passed = valid & (abs(err) <= CAP)
    passed[:3] &= (ref[:3]*pred[:3] > 0) & (abs(err[:3]) <= .05*abs(ref[:3]))
    return dict(values=values.tolist(), shift=delta.tolist(), error=err.tolist(),
                resolved=valid.tolist(), passed=passed.tolist(), joint=bool(all(passed)))


def group(worker, n, radius, wave, held):
    axis, transverse = ([3, -1, 2], [1, 3, 0]) if held else ([-1, 2, 2], [2, 1, 0])
    z = axis/np.linalg.norm(axis)
    x = transverse/np.linalg.norm(transverse)
    omega = 2*np.pi*299792458e9/wave
    pol = np.column_stack([x, np.cross(z, x)])/np.sqrt(2)
    case = dict(geometry(n), wavelength_nm=wave, direction=z.tolist(),
                polarization=pol.tolist(), rtol=1e-12)
    sphere = case["sphere"]
    sphere.update(radius_nm=radius, linear_correction=True, radial_correction=True,
                  harmonic_correction=True, cubic_correction=True)
    orders = (12, 16)

    def solve():
        out = worker(case)["result"]
        if out["status"] != "converged":
            raise ArithmeticError(out["status"])
        return out["moments"]

    def voxel(sites):
        rows = []
        for l in orders:
            f = circular_flux(moments=sites, wavelength_nm=wave, direction=z, transverse=x,
                              spin=1, counter=1j, irradiance_W_m2=1000, nodes=l, cutoff=l)
            rows.append([f[k] for k in KEYS])
        return np.array(rows)

    def continuum(l, d=None):
        if d is None:
            query = dict(task="mie", radius_nm=radius, n=[1.5, .01], wavelength_nm=wave,
                         max_order=l, force_irradiance_W_m2=1000, counter=dict(amplitude=[0, 1]))
            out = worker(query)["result"]["standing"]
            force, watts = out["longitudinal_N"], out["absorption_nm2"]*1e-15
        else:
            out = reference(wave, radius, d, order=l)
            force, watts = out["force"], out["absorption"]*1e-15
        return [force, watts/omega, watts, 0.]

    sites = solve()
    uniform = voxel(sites)
    base = np.array([continuum(l) for l in orders])
    for d in ((-.015, .015) if held else (-.006, .006, -.025, .025)):
        points = np.array([s["center_nm"] for s in sites])
        profile = np.maximum(0, 2*np.linalg.norm(points, axis=1)/radius-1)-17/32
        sphere["site_indices"] = [dict(ijk=s["ijk"], n=[1.5+d*p, .01])
                                  for s, p in zip(sites, profile.tolist())]
        direct = voxel(solve())
        target = np.array([continuum(l, d) for l in orders])
        estimate = base+(direct-uniform)
        # An increment in sideband power need not be positive. Always
        # score actual scattered power outside m=1 at the target.
        estimate[:, 3] = direct[:, 3]
        yield dict(keys=KEYS, axis=axis, n=n, radius_nm=radius, wave=wave, d=d, held=held,
                   target=target.tolist(), mie=base.tolist(), uniform=uniform.tolist(),
                   direct=score(direct, target),
                   increment=score(estimate, target, uniform, direct, base))


if __name__ == "__main__":
    with session() as worker:
        for held in (False, True):
            grid = ([(7,), (136, 153), (473, 578)] if held else
                    [(6, 8), (127, 159), (505, 594)])
            for args in product(*grid):
                for row in group(worker, *args, held):
                    print(json.dumps(row, allow_nan=False), flush=True)
