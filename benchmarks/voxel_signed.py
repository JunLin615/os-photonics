"""Voxel index coefficients and projected winding powers. #1110 comment 8226480954."""
import json
import numpy as np
from os_photonics import session
from os_photonics.shell_profile import response, perturbation
from os_photonics.vector_shell import solve
from graded_spin import geometry
from graded_spatial import score, R, K, CAP, SHIFT
from graded_contrast import uniform
from graded_spectrum import radiation
from shell_interference import geometry as grids
from vector_shell import N, BASE, FINE, COARSE, values
from angular_shell import M


def project(points, coefficients, count, sign):
    mu, _ = np.polynomial.legendre.leggauss(count)
    phi = np.arange(2*count+1)*2*np.pi/(2*count+1)
    u, a = np.meshgrid(mu, phi, indexing="ij")
    s = np.sqrt(1-u*u)
    rays = np.stack([s*np.cos(a), s*np.sin(a), u], axis=2)
    south = np.stack([u*np.cos(a), u*np.sin(a), -s], axis=2)
    basis = np.stack([south, np.cross(rays, south)], axis=2)
    propagator = np.exp(-1j*K*(rays@points.T))
    modes = []
    for k, term in enumerate(coefficients, 1):
        field = K*K*np.einsum("ijcd,ijd->ijc", basis, propagator@term)
        phase = np.exp(1j*(1+sign*k)*a)[..., None]
        modes.append(phase*np.mean(field*phase.conj(), axis=1, keepdims=True))
    return modes


def trial(worker, setup, sign, terms, refs, backgrounds):
    axis, n, frame, _, _, sites, points, vol = setup
    p = points@frame.T
    slope = perturbation(p/R, terms)
    base = geometry(n)
    base.update(direction=frame[2].tolist(), polarization=(frame[:2].T/np.sqrt(2)).tolist())
    base["sphere"].update(linear_correction=True, radial_correction=True,
                          harmonic_correction=True, cubic_correction=True)
    options = dict(order=4, slopes=[dict(ijk=s["ijk"], dn=[z.real, z.imag])
                                    for s, z in zip(sites, slope)])

    def run(**params):
        out = worker(dict(base, **params))["result"]
        if out["status"] != "converged":
            raise ArithmeticError(out["status"])
        np.testing.assert_array_equal(points, [s["center_nm"] for s in out["moments"]])
        return out

    def field(out):
        return (np.array([s["material_field"] for s in out["moments"]])@np.array([1, 1j]))@frame.T

    def norm(x):
        return np.sqrt(vol@np.sum(abs(x)**2, axis=1))

    def get(tol):
        out = run(index_series=options, rtol=tol)
        series = out["index_series"]
        if series["status"] != "converged":
            raise ArithmeticError(series["status"])

        def transform(key):
            return [(np.array(row[key])@np.array([1, 1j]))@frame.T for row in series["terms"]]

        moments = transform("moment_nm3")
        return [field(out)]+transform("material_field"), {
            count: project(p, moments, count, sign) for count in backgrounds}

    low, left = get(1e-10)
    fine, right = get(1e-12)
    field_shift = [norm(a-b)/norm(b) for a, b in zip(low, fine)]
    weights = np.polynomial.legendre.leggauss(20)[1]

    def moment_power(fields):
        return np.array([2*np.pi*1e-15*(weights@np.sum(abs(f[:, 0])**2, axis=1)) for f in fields])

    powers = moment_power(right[20])
    tolerance = abs(moment_power(left[20])/powers-1)
    for d, (ref, target, sensitivity) in refs.items():
        indices = N+d*slope
        sites_n = [dict(ijk=s["ijk"], n=[z.real, z.imag]) for s, z in zip(sites, indices)]
        full = field(run(sphere=dict(base["sphere"], site_indices=sites_n)))
        err = norm(full-sum(d**k*f for k, f in enumerate(fine)))/norm(full)

        def flux(count):
            bg, first = backgrounds[count]
            added = d*first+sum(d**k*right[count][k-1] for k in range(2, 5))
            y, power, _ = radiation(lambda q: (np.zeros((len(q), 3), complex), None), count, bg,
                                    added=added[:, :, None, :])
            return y[0], np.pad(power[0], 20-count)

        a, b = flux(12)
        y, power = flux(20)
        row = score(y, y-a, power.tolist(), None, ref)
        residual = abs(power-target)
        mode_shift = abs(power-b).sum()
        resolved = bool(row["resolved"] and mode_shift <= SHIFT[3]
                        and max(field_shift) <= 1e-5 and max(tolerance) <= 1e-5)
        relative = residual[M != 1].sum()/ref[3]
        joint = resolved and row["joint"] and residual.sum() <= CAP[3] and relative <= .05
        order = np.arange(1, 4)
        wanted = target[21+sign*order]
        direct = abs(powers[:3]*d**(2*order)/wanted-1)
        projected = abs(power[21+sign*order]/wanted-1)
        forbid = power[sign*(M-1) < 0].sum()
        carrier = power[21]-target[21]
        row.update(resolved=resolved, joint=bool(joint), mode_l1_W=residual.sum(),
                   mode_shift_W=mode_shift, other_relative_l1=relative,
                   selection=bool(resolved and forbid <= 1e-24 and abs(carrier) <= 1e-18),
                   forbidden_W=forbid, carrier_delta_W=carrier)
        yield dict(axis=axis, n=n, sign=sign, d=d, field_shift=field_shift, field_error=err,
                   field_pass=bool(resolved and err <= 1e-7), power_shift=tolerance.tolist(),
                   direct=direct.tolist(), projected=projected.tolist(), sensitivity=sensitivity.tolist(),
                   order_pass=((projected <= .05) & (sensitivity <= .005) & resolved).tolist(), row=row)


def experiment(worker, sources, sign):
    terms = [(1, 17, 1), (1, 107, sign*1j)]
    refs = {}
    for d in (.003, .006):
        a, b = [solve(**BASE, **g, shell_index=lambda p: N+d*perturbation(p, terms),
                      irradiance_W_m2=1000) for g in (COARSE, FINE)]
        shift = np.r_[abs(values(a)-values(b)), abs(np.pad(a["power_W"], 2)-b["power_W"]).sum()]
        if not np.all(shift <= SHIFT) or max(abs(v["heat_W"]-v["net_W"]) for v in (a, b)) > SHIFT[2]:
            raise ArithmeticError("reference unresolved")
        target = np.pad(b["power_W"], 10)
        m = 1+sign*np.arange(1, 4)
        refs[d] = (np.r_[values(b), target[M != 1].sum()], target,
                   abs(a["power_W"][8+m]/b["power_W"][10+m]-1))
    bg = {}
    for count in (12, 20):
        m, _, _, _, f = response(**BASE, terms=terms, radial=10, polar=12, azimuth=21, outgoing=count)
        phi = 2*np.pi*np.arange(2*count+1)/(2*count+1)
        bg[count] = uniform(worker, count), np.einsum("amp,tm->atp", f, np.exp(1j*np.outer(phi, m)))
    for setup in sources:
        yield from trial(worker, setup, sign, terms, refs, bg)


if __name__ == "__main__":
    with session() as worker:
        sources = list(grids(worker))
        for sign in (-1, 1):
            for row in experiment(worker, sources, sign):
                print(json.dumps(row, allow_nan=False), flush=True)
