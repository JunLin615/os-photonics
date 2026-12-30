"""Synthetic continuous-density experiment, #1110 comment 8224363210."""
from itertools import product
import json

import numpy as np
from os_photonics import session
from os_photonics.ball_spectrum import spectrum
from graded_spatial import prepare, score, KEYS, K, R, OMEGA

PI = np.pi


def flux(points, density, weights, degree, count):
    def transform(k):
        return spectrum(points_nm=points, density=density, weights=weights,
                        radius_nm=R, wavevectors_per_nm=k, degree=degree)

    return radiation(transform, count)


def radiation(transform, count, background=None, offset=None, added=None, project=None):
    """Beam frame, columns in triples, +i counter and positive lab spin."""
    u, w = np.polynomial.legendre.leggauss(count)
    phi = np.arange(2*count+1)*2*PI/(2*count+1)
    mu, a = np.meshgrid(u, phi, indexing="ij")
    r = np.sqrt(1-mu**2)
    rays = np.stack([r*np.cos(a), r*np.sin(a), mu], axis=2)
    theta = np.stack([mu*np.cos(a), mu*np.sin(a), -r], axis=2)
    tangent = np.stack([theta, np.cross(rays, theta)], axis=2)
    directions = np.vstack([[0, 0, 1], [0, 0, -1], rays.reshape(-1, 3)])
    p, condition = transform(K*directions)
    p = p.reshape(len(directions), -1, 3)
    ext = 4*PI*K*1e-15*((p[:2]@np.array([1, -1j, 0])/np.sqrt(2))*np.array([[1], [-1j]])).imag
    f = K**2*np.einsum("ijkd,ijbd->ijbk", tangent, p[2:].reshape(*mu.shape, -1, 3))
    if project is not None:
        ext, f = project(ext, f)
    if background is not None:
        ext += np.asarray(background["extinction_by_wave_nm2"])[:, None]*1e-15
        s = np.array([[complex(*v["S2"]), 1j*complex(*v["S1"])]
                      for v in background["angular"]])
        f += (1j/K/np.sqrt(2))*np.exp(1j*a[:, :, None, None])*s[:, None, None, :]
    if added is not None:
        f += added
    if offset is not None:
        f *= np.exp(-1j*K*(rays[:, :, :2]@offset))[:, :, None, None]
    modes = np.fft.fftshift(np.fft.fft(f, axis=1), axes=1)/len(phi)
    m = np.arange(-count, count+1)
    angular = 2*PI*1e-15*np.sum(abs(modes)**2, axis=3)
    power = np.einsum("i,ijb->jb", w, angular)
    first = (u*w)@angular.sum(axis=1)
    result = np.stack([(ext[0]-ext[1]-first)/299792458,
                       (ext.sum(axis=0)-m@power)/OMEGA, ext.sum(axis=0)-power.sum(axis=0),
                       power[m != 1].sum(axis=0)], axis=1)
    return result, power.T, condition


def trial(run, n, d, axis, x):
    frame, ref, shift, sphere, solve, sites, points, eps, field, vol = prepare(
        run, n, d, axis, x)
    sphere.update(linear_correction=True, radial_correction=True,
                  harmonic_correction=True, cubic_correction=True)
    sites = solve()["moments"]
    np.testing.assert_array_equal(points, [s["center_nm"] for s in sites])
    solved = np.array([s["material_field"] for s in sites])@np.array([1, 1j])
    density = np.column_stack([field@frame.T, solved@frame.T])*((eps-1)/(4*PI))[:, None]
    heat = [K*1e-15*((vol*eps.imag)@np.sum(abs(e)**2, axis=1)) for e in (field, solved)]
    rows = {}
    for degree in (4, 6):
        args = (points@frame.T, density, vol, degree)
        try:
            coarse = flux(*args, 12)[0]
            y, power, cond = flux(*args, 20)
        except ArithmeticError as exc:
            rows[str(degree)] = dict(unresolved=str(exc))
            continue
        block = rows[str(degree)] = dict(condition=cond)
        for i, key in enumerate(("sampled", "corrected")):
            row = block[key] = score(y[i], y[i]-coarse[i], power[i].tolist(), heat[i], ref)
            row["net_minus_heat_W"] = y[i, 2]-heat[i]
    return dict(axis=axis, n=n, d=d, keys=KEYS, ref=ref.tolist(), shift=shift.tolist(), rows=rows)


if __name__ == "__main__":
    with session() as run:
        for axis, x in [([0, 0, 1], [1, 0, 0]), ([1, 1, 1], [1, -1, 0]),
                        ([1, 2, 3], [2, -1, 0]), ([2, -3, 1], [3, 2, 0])]:
            for n, d in product((6, 7, 8), (-.001, .001)):
                print(json.dumps(trial(run, n, d, axis, x), allow_nan=False), flush=True)
