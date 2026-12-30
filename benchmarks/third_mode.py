"""Synthetic third-mode substitutions. #1110 comment 8226848114."""
import json
import numpy as np

from os_photonics import session
from os_photonics.graded_interior import electric
from os_photonics.graded_sensitivity import quadrature
from os_photonics.shell_profile import perturbation
from os_photonics.vector_shell import solve
from graded_spin import geometry
from graded_spatial import K
from shell_interference import geometry as grids
from vector_shell import BASE, COARSE, FINE, N, R

MU, W = np.polynomial.legendre.leggauss(22)
SCALE = K**2/(4*np.pi)
STEPS = (.003, .006)


def reverse(p, order, angles):
    """Fourier project independent counterpropagating analyzer fields."""
    phi = 2*np.pi*np.arange(angles)/angles
    a, b = np.cos(phi), np.sin(phi)
    phase = np.exp(-1j*np.outer([-2, 4], phi))/angles
    out = np.empty((2, len(MU), 2, len(p), 3), complex)
    for i, u in enumerate(MU):
        s = np.sqrt(1-u*u)
        # Right handed axes theta, -phi, -ray. Undo y sign for phi analyzer.
        frame = np.stack([np.column_stack(v) for v in
                          [(u*a, u*b, -s+0*a), (b, -a, 0*a), (-s*a, -s*b, -u+0*a)]], axis=1)
        pts = (p@frame.transpose(0, 2, 1)).reshape(-1, 3)
        for j, pol in enumerate(((1, 0), (0, -1))):
            field = electric(points_nm=pts, wavelength_nm=532, radius_nm=R,
                             core=N, edge=N, order=order, jones=pol)
            lab = field.reshape(angles, -1, 3)@frame
            out[:, i, j] = (phase@lab.reshape(angles, -1)).reshape(2, -1, 3)
    return out


def mode(p, moments, m, k=K):
    phi = np.arange(45)*2*np.pi/45
    u, a = np.meshgrid(MU, phi, indexing="ij")
    s = np.sqrt(1-u*u)
    rays = np.stack([s*np.cos(a), s*np.sin(a), u], axis=2)
    south = np.stack([u*np.cos(a), u*np.sin(a), -s], axis=2)
    basis = np.stack([south, np.cross(rays, south)], axis=2)
    field = np.exp(-1j*k*(rays@p.T))@moments
    return k*k*np.einsum("ijcd,ijd,j->ic", basis, field, np.exp(-1j*m*phi)/len(phi))


def voxel(worker, setup, g, m, wavelength_nm=532):
    k = 2*np.pi/wavelength_nm
    axis, n, frame, _, _, sites, points, vol = setup
    p = points@frame.T
    base = geometry(n)
    base.update(wavelength_nm=wavelength_nm, direction=frame[2].tolist(), polarization=(frame[:2].T/np.sqrt(2)).tolist(),
                rtol=1e-12)
    base["sphere"].update(linear_correction=True, radial_correction=True,
                          harmonic_correction=True, cubic_correction=True)

    def run(**params):
        out = worker(dict(base, **params))["result"]
        if out["status"] != "converged":
            raise ArithmeticError(out["status"])
        np.testing.assert_array_equal(points, [s["center_nm"] for s in out["moments"]])
        np.testing.assert_array_equal(vol, [s["material_volume_nm3"] for s in out["moments"]])
        return out

    def transform(values):
        return (np.asarray(values)@np.array([1, 1j]))@frame.T

    def total(out):
        return transform([v["moment_nm3"] for v in out["moments"]])

    out = run(index_series=dict(order=3, slopes=[dict(ijk=s["ijk"], dn=[z.real, z.imag])
                                                for s, z in zip(sites, g)]))
    series = out["index_series"]
    if series["status"] != "converged":
        raise ArithmeticError(series["status"])
    terms = series["terms"]
    fields = [transform(row["material_field"]) for row in terms[:2]]
    third = mode(p, transform(terms[2]["moment_nm3"]), m, k)
    baseline = {}
    for d in STEPS:
        index = [dict(ijk=s["ijk"], n=[z.real, z.imag]) for s, z in zip(sites, N+d*g)]
        raw = total(run(sphere=dict(base["sphere"], site_indices=index)))
        baseline[d] = dict(raw=mode(p, raw, m, k), matched=mode(p, raw-total(out), m, k),
                           linear=np.zeros_like(third), direct=d**3*third)
    return fields, baseline


def norm(f):
    return np.sqrt(W@np.sum(abs(f)**2, axis=1))


def pair(z):
    return np.stack([z.real, z.imag], axis=-1).tolist()


def measure(f, ref, shift):
    ratio = np.einsum("i,ij,ij->", W, ref.conj(), f)/norm(ref)**2
    amp = norm(f-ref)/norm(ref)
    power = (norm(f)/norm(ref))**2-1
    return dict(error=amp, power_relative=power, overlap=pair(ratio),
                residual_nm=pair(f-ref), shift=shift, amplitude_pass=bool(shift <= .005 and amp <= .05),
                power_pass=bool(shift <= .005 and abs(power) <= .05))


def contract(readout, volume, g, first, second):
    source = (2*N*g)[:, None]*second+(g*g)[:, None]*first
    return SCALE*np.einsum("ijpc,pc,p->ij", readout, source, volume)


def continuum(sign, p, grid, rule, order):
    terms = [(1, 17, 1), (1, 107, sign*1j)]
    m = 1+sign*3

    def field(d, **kwargs):
        return solve(**BASE, **dict(grid, polar=len(MU)), irradiance_W_m2=1000,
                     shell_index=lambda q: N+d*perturbation(q, terms), **kwargs)

    refs = {}
    for d in STEPS:
        out = field(d)
        ref = np.fft.fft(out["far_nm"], axis=1)[:, m]/grid["azimuth"]
        np.testing.assert_allclose(2*np.pi*1e-15*norm(ref)**2,
                                   out["power_W"][grid["order"]+m], rtol=.0001, atol=0)
        refs[d] = ref
    q, v = quadrature(R, *rule)
    # g vanishes in the core. For a single winding the integrated
    # continuum source has only m, so evaluate in the phi=0 meridian.
    q, v = q[len(q)//2:], v[len(v)//2:]
    probes = np.vstack([p, q])
    g = perturbation(probes/R, terms)
    h = STEPS[-1]
    coeff = field(h, expansion=2, probes_nm=probes)["electric_terms"]
    first, second = coeff[1]/h, coeff[2]/h**2
    receiver = reverse(q, order, 1)[0]
    integral = contract(receiver, v, g[len(p):], first[len(p):], second[len(p):])
    return refs, integral, g[:len(p)], first[:len(p)], second[:len(p)]


def experiment(worker, sources, p, receivers, sign):
    m = 1+sign*3
    solutions = [continuum(sign, p, *args) for args in
                 [(COARSE, (8, 10, 17), 10), (FINE, (10, 12, 21), 12)]]
    i = 0
    for setup in sources:
        axis, n, *_, vol = setup
        sl = slice(i, i+len(vol))
        i += len(vol)
        g = solutions[-1][2][sl]
        (a, b), baseline = voxel(worker, setup, g, m)

        def distance(x, y):
            return np.sqrt((vol@np.sum(abs(x-y)**2, axis=1))/(vol@np.sum(abs(y)**2, axis=1)))

        estimates = []
        for receiver, (_, integral, _, first, second) in zip(receivers, solutions):
            readout = receiver[int(sign > 0), :, :, sl]
            fields = dict(reverse=(a, b), first=(first[sl], b), second=(a, second[sl]),
                          both=(first[sl], second[sl]))
            estimates.append(dict(sphere=integral, **{
                key: contract(readout, vol, g, *pair_) for key, pair_ in fields.items()}))
        shifts = [distance(x[sl], y[sl]) for x, y in zip(solutions[0][3:], solutions[1][3:])]
        errors = [distance(x, y[sl]) for x, y in zip((a, b), solutions[-1][3:])]
        for d in STEPS:
            low, ref = [s[0][d] for s in solutions]
            shift = norm(low-ref)/norm(ref)
            rows = {key: measure(f, ref, shift) for key, f in baseline[d].items()}
            for key, f in estimates[1].items():
                diff = norm(f-estimates[0][key])*d**3/norm(ref)
                rows[key] = measure(f*d**3, ref, max(shift, diff))
            yield dict(axis=axis, n=n, sign=sign, d=d, m=m, ref_nm=pair(ref), ref_shift=shift,
                       field_shift=shifts, field_error=errors, rows=rows)


if __name__ == "__main__":
    with session() as worker:
        sources = list(grids(worker))
        points = np.vstack([p@frame.T for _, _, frame, _, _, _, p, _ in sources])
        receivers = [reverse(points, 10, 17), reverse(points, 12, 21)]
        for sign in (-1, 1):
            for row in experiment(worker, sources, points, receivers, sign):
                print(json.dumps(row, allow_nan=False), flush=True)
