"""Frequency-domain Maxwell equations on conforming linear tetrahedra."""
from itertools import combinations
import math
import warnings

from .yee3d import C, EPS, MU


def _positive(x):
    return type(x) in (float, int) and math.isfinite(x) and x > 0


def _elements(vertices, indices):
    """Global orientation by sorted vertex id. Surface gradients are tangential."""
    import numpy as np

    ids = np.sort(np.asarray(indices), axis=1)
    n = ids.shape[1]
    i, j = np.array(list(combinations(range(n), 2))).T
    xyz = vertices[ids]
    delta = xyz[:, 1:] - xyz[:, :1]
    if n == 4:
        size = abs(np.linalg.det(delta)) / 6
        dual = np.linalg.inv(delta).transpose(0, 2, 1)
    else:
        normal = np.cross(delta[:, 0], delta[:, 1])
        size = np.linalg.norm(normal, axis=1) / 2
        dual = np.stack((np.cross(delta[:, 1], normal),
                         np.cross(normal, delta[:, 0])), axis=1) / (2*size[:, None, None])**2
    grad = np.concatenate((-dual.sum(axis=1, keepdims=True), dual), axis=1)
    curl = 2 * np.cross(grad[:, i], grad[:, j])
    # Whitney forms N_ij = lambda_i grad(lambda_j) - lambda_j grad(lambda_i).
    # Exact integral of lambda_i lambda_j is size * (1 + delta_ij) / (n*(n+1)).
    values = np.zeros((len(ids), len(i), n, 3))
    rows = np.arange(len(i))
    values[:, rows, i] = grad[:, j]
    values[:, rows, j] = -grad[:, i]
    total = values.sum(axis=2)
    flat = values.reshape(len(ids), len(i), n*3)
    gram = flat @ flat.transpose(0, 2, 1) + total @ total.transpose(0, 2, 1)
    mass = gram * (size / (n*(n+1)))[:, None, None]
    return ids[:, np.stack((i, j), axis=1)], size, total / n, curl, mass


def _intensity(mass, u):
    import numpy as np
    return np.einsum("bi,bij,bj->b", u.conj(), mass, u).real


def solve(*, mesh, wavelength_nm, epsilon_r, current_A_m2, boundaries):
    """Solve for peak edge voltages on a validated mesh with scalar passive media."""
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import MatrixRankWarning, spsolve

    def phasors(x, shape):
        a = np.asarray(x)
        if (a.shape != shape + (2,) or a.dtype.kind not in "fiu"
                or not np.isfinite(a).all()):
            raise ValueError("supply finite real and imaginary pairs per tetrahedron")
        return a[..., 0] + 1j*a[..., 1]

    def pairs(x):
        return np.stack((x.real, x.imag), axis=-1).tolist()

    if not _positive(wavelength_nm):
        raise ValueError("use a positive vacuum wavelength in nm")
    groups = mesh["boundaries"]
    if set(boundaries) != set(groups) or any(
            v not in ("pec", "pmc") and not _positive(v) for v in boundaries.values()):
        raise ValueError("set each boundary to pec, pmc or positive relative admittance")

    cells = mesh["tetrahedra"]
    eps = phasors(epsilon_r, (len(cells),))
    if (eps.imag < 0).any():
        raise ValueError("gain is unsupported with exp(-i omega t)")
    current = phasors(current_A_m2, (len(cells), 3))
    k = math.tau / (wavelength_nm*1e-9)
    omega = k*C
    vertices = np.asarray(mesh["vertices_nm"], dtype=float)*1e-9
    local, volume, mean, curl, mass = _elements(vertices, cells)
    edges, inverse = np.unique(local.reshape(-1, 2), axis=0, return_inverse=True)
    index = inverse.reshape(len(cells), 6)
    numbers = {tuple(e): i for i, e in enumerate(edges)}
    free = np.ones(len(edges), dtype=bool)
    rhs = np.zeros(len(edges), complex)
    load = 1j*omega*MU*volume[:, None] * np.einsum("bij,bj->bi", mean, current)
    np.add.at(rhs, index, load)
    rows, cols, entries = [], [], []

    def assemble(ix, matrix):
        rows.append(np.broadcast_to(ix[:, :, None], matrix.shape).ravel())
        cols.append(np.broadcast_to(ix[:, None, :], matrix.shape).ravel())
        entries.append(matrix.ravel())

    stiffness = (curl @ curl.transpose(0, 2, 1))*volume[:, None, None]
    assemble(index, stiffness - (k*k*eps)[:, None, None]*mass)
    ports = {}
    for name, faces in groups.items():
        condition = boundaries[name]
        if condition == "pmc":
            continue
        if condition == "pec":
            for face in faces:
                for edge in combinations(sorted(face), 2):
                    free[numbers[edge]] = False
            continue
        lines, _, _, _, surface = _elements(vertices, faces)
        ix = np.array([[numbers[tuple(e)] for e in row] for row in lines])
        assemble(ix, -1j*k*condition*surface)
        ports[name] = ix, surface, condition

    if not free.any():
        raise ValueError("mesh has no unconstrained edge, refine PEC domain")
    if current.any() and not rhs[free].any():
        raise ValueError("current has no projection on free edges")
    system = coo_matrix((np.concatenate(entries), (np.concatenate(rows), np.concatenate(cols))),
                        shape=(len(edges), len(edges))).tocsr()[free][:, free]
    voltage = np.zeros(len(edges), complex)
    with warnings.catch_warnings():
        warnings.simplefilter("error", MatrixRankWarning)
        try:
            voltage[free] = spsolve(system, rhs[free])
        except MatrixRankWarning as exc:
            raise ValueError("singular edge system, check resonances and materials") from exc
    error = np.linalg.norm(system @ voltage[free] - rhs[free])
    norm = np.linalg.norm(rhs[free])
    u = voltage[index]
    field = np.einsum("bi,bij->bj", u, mean)
    magnetic = np.einsum("bi,bij->bj", u, curl)/(1j*omega*MU)
    absorption = 0.5*omega*EPS*eps.imag*_intensity(mass, u)
    supplied = -0.5*volume*(current.conj()*field).sum(axis=1).real
    flux = {name: float(y/(2*MU*C)*_intensity(surface, voltage[ix]).sum())
            for name, (ix, surface, y) in ports.items()}
    power = float(supplied.sum())
    escape = sum(flux.values(), 0.)
    balance = float(power - escape - absorption.sum())
    relative = float(error/norm if norm else error)
    if not all(np.isfinite(x).all() for x in
               (voltage, field, magnetic, absorption, supplied, power, escape, balance, relative)):
        raise ValueError("nonfinite edge solution or power")
    return dict(wavelength_nm=wavelength_nm, convention="peak exp(-i omega t)",
                edges=edges.tolist(), edge_V=pairs(voltage), free_edges=int(free.sum()),
                field_V_m=pairs(field), magnetic_A_m=pairs(magnetic),
                absorbed_W=absorption.tolist(), source_W=supplied.tolist(),
                boundary_W=flux, input_W=power, escaped_W=escape, residual_W=balance,
                relative_residual=relative)
