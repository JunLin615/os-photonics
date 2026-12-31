"""Synthetic constant fields and an independently forced transmission line."""
from itertools import combinations, permutations, product
import json
import numpy as np
from os_photonics.tetra_wave import solve

omega = 2*np.pi*299792458/(600e-9)
eps0 = 1/(4e-7*np.pi*299792458**2)


def pair(x):
    return np.stack((x.real, x.imag), axis=-1).tolist()


def unpack(x):
    return np.array(x) @ [1, 1j]


def grid(n):
    size = np.array([n, n, 2*n])
    points = np.array(list(product(*(range(k+1) for k in size))))
    index = {tuple(x): i for i, x in enumerate(points)}
    cells = []
    walls = {k: [] for k in "xyz"}
    for p in product(*map(range, size)):
        for axes in permutations(np.eye(3, dtype=int)):
            cell = [index[p]] + [index[tuple(p+q)] for q in np.cumsum(axes, axis=0)]
            cells.append(cell)
            for face in combinations(cell, 3):
                for i, name in enumerate("xyz"):
                    v = points[list(face), i]
                    if (v == 0).all() or (v == size[i]).all():
                        walls[name].append(list(face))
    return dict(vertices_nm=(150*points/n).tolist(), tetrahedra=cells,
                regions=["sample"]*len(cells), boundaries=walls)


mesh = grid(1)
eps = np.array([1+0.2j, 2+0.1j]*6)
target = np.array([5-6j, -8j, 12])
current = 1j*omega*eps0*eps[:, None]*target
args = dict(mesh=mesh, wavelength_nm=600, epsilon_r=pair(eps),
            current_A_m2=pair(current), boundaries=dict.fromkeys("xyz", "pmc"))
out = solve(**args)
json.dumps(out, allow_nan=False)
assert np.max(abs(unpack(out["field_V_m"]) - target)) < 1e-11
assert np.max(abs(unpack(out["magnetic_A_m"]))) < 1e-13
expected = (omega*eps0/2)*eps.imag*(150e-9)**3/6*np.vdot(target, target).real
np.testing.assert_allclose(out["absorbed_W"], expected, rtol=1e-12, atol=0)
assert abs(out["residual_W"]) < out["input_W"]*1e-12
for changes in [dict(epsilon_r=pair(eps.conj())), dict(boundaries={}),
                dict(boundaries=dict(x="pec", y=-1, z="pmc")), dict(current_A_m2=[])]:
    try:
        solve(**{**args, **changes})
    except ValueError:
        pass
    else:
        raise AssertionError(changes)

# E_x(z) = 1 - i cos(k(z-L/2)) at L=lambda/2. E_x=1 at either end.
# Thus the sum of both outgoing powers is area / vacuum impedance.
exact = (150e-9)**2 / (4e-7*np.pi*299792458)
previous = np.array([np.inf]*3)
for n in (1, 2, 4):
    mesh = grid(n)
    cells = mesh["tetrahedra"]
    out = solve(mesh=mesh, wavelength_nm=600, epsilon_r=[[1, 0]]*len(cells),
                current_A_m2=[[[0, omega*eps0], [0, 0], [0, 0]]]*len(cells),
                boundaries=dict(x="pec", y="pmc", z=1))
    assert abs(out["residual_W"]) < exact*1e-11
    assert out["relative_residual"] < 1e-11
    phase = np.pi*(np.array(mesh["vertices_nm"])[cells, 2].mean(axis=1)/300-0.5)
    e = unpack(out["field_V_m"]) - (1-1j*np.cos(phase))[:, None]*[1, 0, 0]
    h = unpack(out["magnetic_A_m"])*(4e-7*np.pi*299792458) - np.sin(phase)[:, None]*[0, 1, 0]
    errors = np.array([abs(out["escaped_W"]/exact-1), np.linalg.norm(e)/len(e)**0.5,
                       np.linalg.norm(h)/len(h)**0.5])
    print(n, out["free_edges"], out["escaped_W"], errors)
    assert (errors < previous).all()
    previous = errors
assert (errors < [0.05, 0.1, 0.1]).all()
