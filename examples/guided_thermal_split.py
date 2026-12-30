"""Resolve the first thermal numerator by integrating across each simplex."""
from math import pi
import numpy as np
from numpy.polynomial.legendre import leggauss
from os_photonics.guided_adjoint import guided_modulation
from guided_modulation import model, HEAT, E, CV, K, L, ALPHA, FORCE
from guided_inertia import RHO, DAMPING, F0
from guided_modes import exact, integrate


def temperature(z, hz):
    k = np.sqrt(2j*pi*hz*CV/K)
    return HEAT*np.sinh(k*(L-z))/(K*L**2*k*np.cosh(k*L))


def averages(z, hz, order):
    lo, hi = z.min(axis=1), z.max(axis=1)
    assert np.all(hi > lo) and np.all((z == lo[:, None]) | (z == hi[:, None]))
    count = np.sum(z == hi[:, None], axis=1)
    x, weights = leggauss(order)
    t = (1+x)/2
    # A uniform tetrahedral point has Dirichlet(1,1,1,1)
    # barycentric coordinates. Sum those on the upper plane.
    density = np.array([3*(1-t)**2, 6*t*(1-t), 3*t**2])[count-1]
    depth = lo[:, None]+(hi-lo)[:, None]*t
    return (density*temperature(depth, hz)) @ (weights/2)


def split(n):
    data = model(n)
    result = guided_modulation(**data, frequencies_Hz=[r*F0 for r in (.9, 1, 1.1)],
                               capacity="consistent", first_mode=True,
                               inertia=dict(density_kg_m3=[RHO], mass_per_s=DAMPING, stiffness_s=0))
    solid = data["structure"]
    z = np.array(solid["nodes_m"])[solid["tetrahedra"], 2]
    kernel = np.asarray(result["first_thermal_numerator_m_per_K_s2"])
    for row in result["rows"]:
        hz = row["frequency_Hz"]
        modal = row["first_mode"]
        d = complex(*modal["denominator_per_s2"])
        heat, pressure = integrate(modal, data["opd_weights"])
        # Rear displacement is zero, side normals have zero z component.
        uniform = -E*ALPHA*L**2*pressure*d/FORCE
        assert abs(kernel.sum()/uniform-1) < 1e-10
        reference = exact(hz)[1][0]
        low, a = (kernel @ averages(z, hz, order) for order in (12, 24))
        assert abs((a-low)/reference) <= 1e-9
        b = kernel @ temperature(z, hz).mean(axis=1)
        c = heat*d
        parts = np.asarray([a-reference, b-a, c-b])/reference
        assert abs(parts.sum()-(c/reference-1)) < 1e-12
        print(n, hz/F0, parts, abs(parts), abs(c/reference-1))
        yield abs(parts)


if __name__ == "__main__":
    for n in (2, 4, 8):
        print(n, (np.array(list(split(n))) <= .05).sum(axis=0))
