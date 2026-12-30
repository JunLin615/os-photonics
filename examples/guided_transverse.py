"""Synthetic nonuniform pump and two-probe difference on a guided cube."""
from math import pi, sqrt
import numpy as np
from numpy.polynomial.legendre import leggauss
from os_physics import solve
from os_photonics.guided_adjoint import guided_modulation
from guided_modulation import model, E, L, CV, K, ALPHA, HEAT, FORCE
from guided_inertia import RHO, F0, DAMPING
from guided_modes import integrate


PEAK = sqrt(5)*F0
RATIOS = (.9, .97, 1., 1.03, 1.1)


def harmonic(xy):
    return np.cos(pi*xy).prod(axis=-1)


def weights(xy, faces, order, pump=lambda p: 1+.8*harmonic(p), probe=lambda p: .6*harmonic(p)):
    """Integrate each triangle's barycentric hats against 1 and cos(x)cos(y)."""
    r, w = leggauss(order)
    u, v = np.meshgrid((1+r)/2, (1+r)/2)
    basis = np.stack([1-u, u*(1-v), u*v], axis=-1).reshape(-1, 3)
    rule = (u*np.outer(w, w)/4).ravel()
    vertices = xy[faces]
    jacobian = abs(np.linalg.det(vertices[:, 1:]-vertices[:, :1]))
    samples = basis @ vertices
    def distribute(values):
        blocks = jacobian[:, None]*((values*rule) @ basis)
        return np.bincount(faces.ravel(), weights=blocks.ravel(), minlength=len(xy))
    return distribute(pump(samples)), distribute(probe(samples))


def build(n, depth=16, **profiles):
    data = model(n)
    mesh = solve(dict(kind="mesh", frame="bench", size_m=[L]*3, shape=[n, n, depth], mirror_axes="xy"))
    nodes, cells = mesh["nodes_m"], mesh["tetrahedra"]
    front, bath = mesh["node_sets"]["z-"], mesh["node_sets"]["z+"]
    fixed = [3*i+j for i in range(len(nodes)) for j in (0, 1)]+[3*i+2 for i in bath]
    data["structure"].update(nodes_m=nodes, tetrahedra=cells, material_ids=[0]*len(cells), fixed=fixed)
    triangles = mesh["faces"]["z-"]
    local = {v: i for i, v in enumerate(front)}
    faces = np.array([[local[i] for i in t] for t in triangles])
    xy = np.array(nodes)[front, :2]/L
    pump, probe = weights(xy, faces, 12, **profiles)
    assert np.max(abs(np.array([pump, probe])-weights(xy, faces, 8, **profiles))) <= 1e-12
    assert min(pump) > 0 and abs(sum(pump)-1) < 1e-12 and abs(sum(probe)) < 1e-12
    data.update(bath_nodes=bath, observe=front, triangles=triangles, opd_weights=probe.tolist(),
                source="cosine pair half difference", capacity="consistent",
                inertia=dict(density_kg_m3=[RHO], mass_per_s=DAMPING, stiffness_s=0))
    return data, pump, harmonic(xy)


def exact(hz, order, transverse_order=2, overlap=.8*.6/4):
    """Separated continuum displacement and isolated mixed pole for the same drive."""
    w = 2*pi*hz
    transverse = transverse_order*(pi/L)**2
    k = np.sqrt(1j*w*CV/K+transverse)
    q = np.sqrt((w*w-1j*w*DAMPING)*RHO/E-transverse/2)
    r, weights = leggauss(order)
    s = (r+1)/2  # distance from rear divided by L
    thermal = np.sinh(k*L*s)/(k*np.cosh(k*L))
    heat = -2*overlap*ALPHA*HEAT/(K*L)
    full = [heat*(weights @ (thermal*np.cos(q*L*s)))/(2*np.cos(q*L)),
            2*overlap*FORCE*np.tan(q*L)/(E*q*L**2)]
    beta = pi/(2*L)
    denominator = (2*pi*F0)**2*(1+2*transverse_order)-w*w+1j*w*DAMPING
    mode = [heat*(weights @ (thermal*np.cos(pi*s/2)))*beta*E/(RHO*L),
            4*overlap*FORCE/(RHO*L**3)]
    return np.array(full), np.array(mode)/denominator, denominator


def split(row, pump, pattern):
    hz = row["frequency_Hz"]
    full, target, denominator = exact(hz, 48)
    assert max(abs(a[0]/b[0]-1) for a, b in zip(exact(hz, 24)[:2], (full, target))) <= 1e-9
    mode = row["mode"]
    shape = np.array(mode["front_shape_per_sqrt_kg"])
    correlation = (pattern @ shape)/np.linalg.norm(pattern)/np.linalg.norm(shape)
    if abs(correlation) < .95:
        raise ValueError("unresolved mixed transverse mode")
    readout = np.sign(correlation)*mode["readout_per_sqrt_kg"]
    reference = .3*sqrt(8/(RHO*L**3))
    raw = np.array(integrate(row, pump))
    selected = np.array(integrate(mode, pump))
    retuned = selected*complex(*mode["denominator_per_s2"])/denominator
    reprobed = retuned*reference/readout
    parts = np.array([raw-full, selected-retuned, retuned-reprobed,
                      reprobed-target, raw-selected-(full-target)])
    assert np.allclose(parts[0], parts[1:].sum(axis=0), rtol=1e-9, atol=1e-29)
    return np.column_stack([parts/full, parts.sum(axis=1)/full.sum()])


def study(n, depth=16):
    data, pump, pattern = build(n, depth)
    result = guided_modulation(**data, mode_rank=4, frequencies_Hz=[r*PEAK for r in RATIOS])
    print(n, "pole Hz", result["rows"][0]["mode"]["natural_Hz"], "reference", PEAK)
    for row in result["rows"]:
        errors = split(row, pump, pattern)
        print(n, row["frequency_Hz"], errors)
        yield errors


if __name__ == "__main__":
    for n in (4, 8, 12):
        errors = abs(np.array(list(study(n))))
        passed = errors <= .05
        print("counts", n, passed.sum(axis=0).tolist(), passed[:, 0].all(axis=1).sum(),
              passed.all(axis=(1, 2)).sum(), "max", errors.max(axis=(0, 2)))
