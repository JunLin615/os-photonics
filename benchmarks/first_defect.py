"""Localize the first-order defect before applying the inverse. #1110 comment 8229690082."""
import json
import numpy as np
from os_photonics import session
from os_photonics.winding_fit import reconstruct
from local_winding import local, electric
from held_windings import step, references, boundary, prepare, solve
from third_mode import BASE, N, R, COARSE, FINE, MU, W, STEPS, pair, measure, norm, geometry


def trial(worker, axis, transverse, n, wave):
    frame, _, _, _, _, sites, p, _, _, vol = prepare(worker, n, 0, axis, transverse)
    points = p@frame.T
    g = .006*step(points/R, 2)
    case = geometry(n)
    case.update(wavelength_nm=wave, direction=frame[2].tolist(), rtol=1e-12,
                polarization=(frame[:2].T/np.sqrt(2)).tolist())
    case["sphere"].update(linear_correction=True, radial_correction=True,
                          harmonic_correction=True, cubic_correction=True)
    slopes = [dict(ijk=s["ijk"], dn=[z.real, z.imag]) for s, z in zip(sites, g)]
    refs, predictions, closure = [], [], []
    for i, grid in enumerate((COARSE, FINE)):
        ref, args, green = references(wave, 2, i)
        refs.append(ref)
        zero = electric(points_nm=points, wavelength_nm=wave, radius_nm=R, core=N, edge=N,
                        jones=np.array([1, 1j])/np.sqrt(2), counter=1j, order=grid["order"])
        first = boundary(**dict(BASE, wavelength_nm=wave), **dict(grid, polar=len(MU)),
                         irradiance_W_m2=1000, shell_index=lambda q: N+.006*step(q, 2),
                         expansion=1, probes_nm=points)["electric_terms"][1]
        probe = [dict(ijk=s["ijk"], E0=pair(a), E1=pair(b), selected=bool(r >= .8*R))
                 for s, a, b, r in zip(sites, zero@frame, first@frame, np.linalg.norm(p, axis=1))]
        series = dict(order=1, slopes=slopes, first_defect=probe)
        out = worker(dict(case, index_series=series))["result"]["index_series"]
        if out["status"] != "converged":
            raise ArithmeticError(out["status"])

        def read(field):
            return (np.asarray(field)@np.array([1, 1j]))@frame.T

        fields = {}
        for name in ("background", "selected", "complement"):
            report = out["first_defect"][name]
            if report["status"] != "converged":
                raise ArithmeticError(report["status"])
            fields[name] = read(report["delta_E"])
        frozen = read(out["terms"][0]["material_field"])
        np.testing.assert_allclose(sum(fields.values())+first, frozen, atol=1e-12, rtol=0)
        q = green["points_nm"]
        known = local(points, wave, 2, grid["order"])
        target = local(q.reshape(-1, 3), wave, 2, grid["order"])

        def project(field):
            fit = reconstruct(points_nm=points, volume_nm3=vol, field=field-known,
                              targets_nm=q.reshape(-1, 3), radius_nm=R, mode=3, degree=4)
            fixed = (fit["field"]+target).reshape(q.shape)
            return solve(**args, prescribed={1: fixed})["far_nm"][-1]

        base = project(first)
        value = project(frozen)
        parts = {key: project(first+v)-base for key, v in fields.items()}
        closure.append(norm(base+sum(parts.values())-value)/norm(value))
        predictions.append((base, value, parts))
    base, value, parts = predictions[-1]
    for d in STEPS:
        scale = (d/.006)**3
        low, ref = [r[d] for r in refs]
        power = [2*np.pi*1e-15*norm(v)**2 for v in (low, ref)]
        pred = value*scale
        budget = dict(sampled=scale*base-ref, **{k: scale*v for k, v in parts.items()})
        watts = {k: 2*np.pi*1e-15*np.einsum("i,ij,ij->", W, (ref+pred).conj(), v).real
                 for k, v in budget.items()}
        shift = max(norm(low-ref), norm(pred-scale*predictions[0][1]))/norm(ref)
        status = "weak" if min(power) <= 1e-36 else "unstable" if shift > .005 else "resolved"
        yield dict(axis=axis, n=n, wave=wave, d=d, closure=closure, powers_W=power, signed_W=watts,
                   differences_nm={k: pair(v) for k, v in budget.items()}, status=status,
                   score=measure(pred, ref, shift) if status == "resolved" else None)


if __name__ == "__main__":
    with session() as worker:
        for axis, transverse, held in [([1, 2, 3], [2, -1, 0], False), ([3, -1, 4], [1, 3, 0], False),
                                      ([1, 3, -2], [3, -1, 0], True), ([-2, 1, 4], [1, 2, 0], True)]:
            for n in ((7,) if held else (6, 8)):
                for wave in ((515,) if held else (532, 488)):
                    for row in trial(worker, axis, transverse, n, wave):
                        print(json.dumps(row, allow_nan=False), flush=True)
