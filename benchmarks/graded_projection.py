"""Separate fixed-site sampling from field replacement on #903 graded spheres."""
import numpy as np

from os_photonics import session
from os_photonics.cylindrical_recoil import amplitudes
from os_photonics.graded_interior import electric

from graded_spin import geometry, drive, index, target, R, OMEGA

K = 2*np.pi/532
JONES = np.array([1, 1j])/np.sqrt(2)


def sample(points, d):
    return electric(points_nm=points, wavelength_nm=532, radius_nm=R, counter=1j,
                    core=1.5+.01j-17*d/32, edge=1.5+.01j+15*d/32, jones=JONES)


def volume(d):
    # Axisymmetric |E|^2 for circular drive. Split the integral at the kink.
    u, w = np.polynomial.legendre.leggauss(20)
    r = np.concatenate([(u+1)/4, (u+3)/4])[:, None]
    z = r*u
    points = R*np.column_stack(((r*np.sqrt(1-u*u)).ravel(), np.zeros(z.size), z.ravel()))
    field = sample(points, d)
    density = K*.02*(1.5+d*(np.maximum(0, 2*r-1)-17/32))
    heat = density*np.sum(abs(field)**2, axis=1).reshape(z.shape)
    return 2*np.pi*R**3*(np.tile(w, 2)@(r*r*heat)@w)/4


def homogeneous(run, points):
    pol = np.column_stack((JONES.real, JONES.imag)).tolist()
    out = run(dict(task="mie", radius_nm=R, n=[1.5, .01], max_order=12,
                   wavelength_nm=532, force_irradiance_W_m2=1000,
                   counter=dict(amplitude=[0, 1]), incident_xy=pol,
                   interior_nm=points.tolist()))["result"]
    field = np.array([v["E"] for v in out["interior"]])@np.array([1, 1j])
    return np.max(abs(sample(points, 0)-field))


def evaluate(run, d, n, diagonal, sites, ref):
    case = geometry(n)
    case["sphere"]["site_indices"] = [
        dict(ijk=s["ijk"], n=index(s["center_nm"], d)) for s in sites]
    out, z, x = drive(run, case, diagonal)
    frame = np.stack([x, np.cross(z, x), z])
    points = np.array([s["center_nm"] for s in out["moments"]])
    volumes = np.array([s["material_volume_nm3"] for s in out["moments"]])
    eps = np.array([complex(*index(p, d))**2 for p in points])
    E = sample(points@frame.T, d)@frame
    heat = K*((volumes*eps.imag)@np.sum(abs(E)**2, axis=1))
    bias = heat*1e-15/OMEGA-ref
    shift = (out["absorption_nm2"]-heat)*1e-15/OMEGA
    P = E*(volumes*(eps-1)/(4*np.pi))[:, None]
    projected = [dict(center_nm=r, moment_nm3=np.column_stack((p.real, p.imag)))
                 for r, p in zip(points, P)]
    args = dict(direction=z, wavelength_nm=532, nodes=20, cutoff=20)
    m, _, w, base = amplitudes(moments=projected, **args)
    total = amplitudes(moments=out["moments"], **args)[3]
    delta = total-base

    def product(a, b):
        return 1e-15*(w@np.sum((a[:, m != 1].conj()*b[:, m != 1]).real, axis=(1, 2)))

    geom, cross, change = product(base, base), 2*product(base, delta), product(delta, delta)
    np.testing.assert_allclose(geom+cross+change, product(total, total), atol=1e-28, rtol=1e-12)
    print(d, n, diagonal, bias, shift, geom, cross, change, product(total, total))
    return abs(bias) <= 1e-32, geom <= 1e-17


if __name__ == "__main__":
    with session() as run:
        grids = {n: drive(run, geometry(n), False)[0]["moments"] for n in (6, 7, 8)}
        points = np.array([s["center_nm"] for grid in grids.values() for s in grid])
        error = homogeneous(run, points)
        print("homogeneous E max", error)
        if not error <= 1e-9:
            raise ArithmeticError("homogeneous field mismatch")
        print("d cells diagonal sampled_heat_bias_Nm field_shift_Nm geom_W cross_W delta_W total_W")
        cases = []
        for d in (-.001, .001):
            ref = target(run, d)
            error = volume(d)-ref*OMEGA*1e15
            print("volume minus exterior nm²", error)
            if not abs(error) <= .001:
                raise ArithmeticError("volume heat mismatch")
            cases.extend(evaluate(run, d, n, diagonal, grid, ref)
                         for diagonal in (False, True) for n, grid in grids.items())
        print("sampling passes", np.sum(cases, axis=0))
