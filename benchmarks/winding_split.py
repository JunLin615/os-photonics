"""Signed third-sideband power budget. #1110 comment 8229376772."""
import json
import numpy as np
from os_photonics import session
from os_photonics.winding_fit import reconstruct
from held_windings import step, references, solve, boundary, prepare
from third_mode import BASE, N, R, MU, W, COARSE, FINE, STEPS, voxel, norm, pair, measure


def budget(ref, green, sampled, frozen):
    """Telescope complex fields before taking real power projections."""
    factor = 2*np.pi*1e-15

    def inner(a, b):
        return np.einsum("i,ij,ij->", W, a.conj(), b)

    parts = dict(green=green-ref, reconstruction=sampled-green, voxel=frozen-sampled)
    watts = {k: factor*inner(ref+frozen, v).real for k, v in parts.items()}
    error = frozen-ref
    aligned = inner(ref, error)/norm(ref) if norm(ref) else 0j
    orthogonal = error-aligned*ref/norm(ref) if norm(ref) else error
    return dict(terms_nm={k: pair(v) for k, v in parts.items()},
                norms_nm={k: norm(v) for k, v in parts.items()}, signed_W=watts,
                linear_W=2*factor*inner(ref, error).real, quadratic_W=factor*norm(error)**2,
                aligned_nm=pair(aligned), orthogonal_nm=norm(orthogonal),
                difference_W=factor*(norm(frozen)**2-norm(ref)**2))


def trial(worker, setup, wave, j, correction=None):
    axis, n, frame, *_, p, vol = setup
    points = p@frame.T
    fields, _ = voxel(worker, setup, step(points/R, j), 1+3*j, wave)
    refs, predictions = [], []
    for i, grid in enumerate((COARSE, FINE)):
        ref, args, green = references(wave, j, i)
        refs.append(ref)
        exact = boundary(**dict(BASE, wavelength_nm=wave), **dict(grid, polar=len(MU)),
                         irradiance_W_m2=1000, shell_index=lambda q: N+.006*step(q, j),
                         expansion=1, probes_nm=points)["electric_terms"][1]
        q = green["points_nm"]
        out = dict(green=green["far_nm"][-1])
        if correction is not None:
            known = correction(points, wave, j, grid["order"])
            target = correction(q.reshape(-1, 3), wave, j, grid["order"])
        for name, field in (("sampled", exact), ("frozen", fields[0]*.006)):
            fit = reconstruct(points_nm=points, volume_nm3=vol, field=field,
                              targets_nm=q.reshape(-1, 3), radius_nm=R, mode=1+j, degree=4)
            out[name] = solve(**args, prescribed={1: fit["field"].reshape(q.shape)})["far_nm"][-1]
            if correction is not None:
                fit = reconstruct(points_nm=points, volume_nm3=vol, field=field-known,
                                  targets_nm=q.reshape(-1, 3), radius_nm=R, mode=1+j, degree=4)
                fixed = (fit["field"]+target).reshape(q.shape)
                out[name+"_corrected"] = solve(**args, prescribed={1: fixed})["far_nm"][-1]
        predictions.append(out)
    for d in STEPS:
        low, ref = [r[d] for r in refs]
        scale = (d/.006)**3
        values = {k: scale*v for k, v in predictions[-1].items()}
        powers = [2*np.pi*1e-15*norm(v)**2 for v in (low, ref)]
        row = dict(axis=axis, n=n, wave=wave, winding=j, d=d, powers_W=powers,
                   ref_nm=pair(ref), shift_nm=norm(low-ref), **budget(ref, values["green"], values["sampled"],
                                                           values["frozen"]))
        if min(powers) <= 1e-36:
            yield dict(row, status="weak")
            continue
        shift = norm(low-ref)/norm(ref)
        scores = {k: measure(v, ref, max(shift, norm(v-scale*predictions[0][k])/norm(ref)))
                  for k, v in values.items()}
        yield dict(row, status="resolved" if shift <= .005 else "unstable", scores=scores)


if __name__ == "__main__":
    with session() as worker:
        for axis, transverse in [([1, 2, 3], [2, -1, 0]), ([3, -1, 4], [1, 3, 0])]:
            for n in (6, 8):
                frame, _, _, sphere, run, sites, p, _, _, vol = prepare(worker, n, 0, axis, transverse)
                setup = axis, n, frame, sphere, run, sites, p, vol
                for wave in (532, 488):
                    for j in (-1, 1, -2, 2):
                        for row in trial(worker, setup, wave, j):
                            print(json.dumps(row, allow_nan=False), flush=True)
