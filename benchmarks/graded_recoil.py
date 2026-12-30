"""Vector controls for the original radial sign failures. #1110 comment 8229910019."""
import json
from functools import lru_cache
from itertools import product
import numpy as np
from os_photonics import session
from os_photonics.volume_recoil import integrate
from os_photonics.graded_interior import electric
from os_photonics.graded_sensitivity import quadrature
from graded_spatial import R, SHIFT, CAP, prepare, score, record

N = 1.5+.01j


def sampled(points, volume, d, i):
    field = electric(points_nm=points, wavelength_nm=532, radius_nm=R, counter=1j,
                     core=N-17*d/32, edge=N+15*d/32, jones=np.array([1, 1j])/np.sqrt(2),
                     order=10+2*i)
    index = N+d*(np.maximum(0, 2*np.linalg.norm(points, axis=1)/R-1)-17/32)
    return field*((index**2-1)*volume)[:, None]


@lru_cache(None)
def background(i):
    points, volume = quadrature(R, 8+2*i, 10+2*i, 21+4*i)
    return points, sampled(points, volume, 0., i)


def read(points, density, i):
    out = integrate(points_nm=points, polarization_nm3=density, wavelength_nm=532,
                    irradiance_W_m2=1000, counter=1j, spin=1, polar=12+4*i, azimuth=25+8*i)
    other = out["power_W"][out["m"] != 1].sum()
    return np.r_[out["axial_N"], out["torque_Nm"], out["net_W"], other,
                 out["force_N"][:2], out["torque_vector_Nm"][:2]], out["power_W"]


def trial(worker, axis, transverse, n, d):
    frame, ref, shift, sphere, solve, _, p, _, _, vol = prepare(worker, n, d, axis, transverse)
    points = p@frame.T
    perturbed = sphere.pop("site_indices")
    fields, controls = {}, {}
    for key in ("raw", "corrected"):
        if key == "corrected":
            sphere.update(linear_correction=True, radial_correction=True,
                          harmonic_correction=True, cubic_correction=True)
        for suffix, sites in (("_uniform", None), ("", perturbed)):
            if sites is None:
                sphere.pop("site_indices", None)
            else:
                sphere["site_indices"] = sites
            out = solve()
            moments = out["moments"]
            np.testing.assert_array_equal(p, [s["center_nm"] for s in moments])
            fields[key+suffix] = 4*np.pi*((np.asarray([s["moment_nm3"] for s in moments])
                                           @np.array([1, 1j]))@frame.T)
            if not suffix:
                controls[key] = record(moments, frame, out["absorption_nm2"]*1e-15, ref)
    grids = []
    for i in (0, 1):
        q, base = background(i)
        values = {key: read(points, fields[key], i) for key in controls}
        changes = {key: fields[key]-fields[key+"_uniform"] for key in controls}
        changes["sampled"] = sampled(points, vol, d, i)-sampled(points, vol, 0., i)
        for key, delta in changes.items():
            values[key+"_matched"] = read(np.vstack([q, points]), np.vstack([base, delta]), i)
        grids.append(values)
    rows = {}
    for key, (fine, power) in grids[1].items():
        change = fine-grids[0][key][0]
        control = controls.get(key)
        if control:
            assert np.all(abs(fine[:4]-control["values"]) <= SHIFT)
        result = score(fine[:4], change[:4], power.tolist(), control["heat_W"] if control else None, ref)
        transverse = np.array([np.linalg.norm(a) for a in (fine[4:6], fine[6:])])
        motion = np.array([np.linalg.norm(a) for a in (change[4:6], change[6:])])
        vector = result["joint"] and np.all(transverse <= CAP[:2]) and np.all(motion <= SHIFT[:2])
        rows[key] = dict(result, transverse=fine[4:].tolist(), drift=change[4:].tolist(),
                         full_pass=bool(vector))
    return dict(axis=axis, n=n, d=d, ref=ref.tolist(), reference_shift=shift.tolist(), rows=rows)


if __name__ == "__main__":
    with session() as worker:
        for axis, transverse in [([0, 0, 1], [1, 0, 0]), ([1, 1, 1], [1, -1, 0]),
                                 ([1, 2, 3], [2, -1, 0])]:
            for n, d in product((6, 7, 8), (-.001, .001)):
                print(json.dumps(trial(worker, axis, transverse, n, d), allow_nan=False), flush=True)
