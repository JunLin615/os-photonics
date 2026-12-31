"""Frequency-domain Maxwell equations on conforming linear tetrahedra."""
from itertools import combinations
import math

from .yee3d import C, EPS, MU


def _positive(x):
    return type(x) in (float, int) and math.isfinite(x) and x > 0


def _elements(vertices, indices, tensor=None):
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
    left = flat if tensor is None else (values @ tensor[:, None]).reshape(flat.shape)
    left_sum = total if tensor is None else total @ tensor
    gram = left @ flat.transpose(0, 2, 1) + left_sum @ total.transpose(0, 2, 1)
    mass = gram * (size / (n*(n+1)))[:, None, None]
    return ids[:, np.stack((i, j), axis=1)], size, total / n, curl, mass


def _intensity(mass, u):
    import numpy as np
    return np.einsum("bi,bij,bj->b", u.conj(), mass, u).real


def _pairs(x):
    import numpy as np
    return np.stack((x.real, x.imag), axis=-1).tolist()


def _phasors(x, shape):
    import numpy as np
    a = np.asarray(x)
    if a.shape != shape + (2,) or a.dtype.kind not in "fiu" or not np.isfinite(a).all():
        raise ValueError(f"supply finite real and imaginary pairs for shape {shape}")
    return a[..., 0] + 1j*a[..., 1]


def _material(rows, n):
    """Loss is the anti-Hermitian part divided by i, including for biased media."""
    import numpy as np
    if len(rows) != n:
        raise ValueError("one scalar or xyz tensor per tetrahedron required")
    tensor = np.empty((n, 3, 3), complex)
    for i, row in enumerate(rows):
        if np.shape(row) == (2,):
            value = _phasors(row, ())
            if value.imag < 0:
                raise ValueError("gain is unsupported with exp(-i omega t)")
            tensor[i] = value*np.eye(3)
        else:
            tensor[i] = _phasors(row, (3, 3))
    loss = (tensor - tensor.conj().transpose(0, 2, 1))/(2j)
    eig = np.linalg.eigvalsh(loss)
    if (eig[:, 0] < -32*np.finfo(float).eps*abs(eig).max(axis=1)).any():
        raise ValueError("loss tensor must be positive semidefinite")
    return tensor, loss


def solve(*, mesh, wavelength_nm, epsilon_r, boundaries, current_A_m2=None,
          mu_r=None, absorber_regions=(), incident_V_m=None):
    """Solve one coherent drive. See prepare for repeated drives."""
    run = prepare(mesh=mesh, wavelength_nm=wavelength_nm, epsilon_r=epsilon_r,
                  boundaries=boundaries, mu_r=mu_r, absorber_regions=absorber_regions)
    return run(current_A_m2=current_A_m2, incident_V_m=incident_V_m)


def prepare(*, mesh, wavelength_nm, epsilon_r, boundaries, mu_r=None, absorber_regions=()):
    """Factor a fixed mesh and return run(*, current_A_m2=None, incident_V_m=None)."""
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import splu

    if not _positive(wavelength_nm):
        raise ValueError("use a positive vacuum wavelength in nm")
    groups = mesh["boundaries"]
    if set(boundaries) != set(groups) or any(
            v not in ("pec", "pmc") and not _positive(v) for v in boundaries.values()):
        raise ValueError("set each boundary to pec, pmc or positive relative admittance")

    cells = mesh["tetrahedra"]
    n = len(cells)
    eps, loss = _material(epsilon_r, n)
    mu, mu_loss = _material([[1, 0]]*n if mu_r is None else mu_r, n)
    try:
        inverse_mu = np.linalg.inv(mu)
    except np.linalg.LinAlgError as exc:
        raise ValueError("singular relative permeability") from exc
    if not isinstance(absorber_regions, (list, tuple)) or set(absorber_regions)-set(mesh["regions"]):
        raise ValueError("expected a list of absorber region names from mesh")
    artificial = np.isin(mesh["regions"], absorber_regions)
    k = math.tau / (wavelength_nm*1e-9)
    omega = k*C
    vertices = np.asarray(mesh["vertices_nm"], dtype=float)*1e-9
    local, volume, mean, curl, mass = _elements(vertices, cells, eps)
    edges, inverse = np.unique(local.reshape(-1, 2), axis=0, return_inverse=True)
    index = inverse.reshape(len(cells), 6)
    numbers = {tuple(e): i for i, e in enumerate(edges)}
    free = np.ones(len(edges), dtype=bool)
    rows, cols, entries = [], [], []

    def assemble(ix, matrix):
        rows.append(np.broadcast_to(ix[:, :, None], matrix.shape).ravel())
        cols.append(np.broadcast_to(ix[:, None, :], matrix.shape).ravel())
        entries.append(matrix.ravel())

    stiffness = (curl @ inverse_mu @ curl.transpose(0, 2, 1))*volume[:, None, None]
    assemble(index, stiffness - k*k*mass)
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
        lines, area, trace, _, surface = _elements(vertices, faces)
        ix = np.array([[numbers[tuple(e)] for e in row] for row in lines])
        assemble(ix, -1j*k*condition*surface)
        # Orthogonal tangent projection via oriented face normal.
        xyz = vertices[np.asarray(faces)]
        normal = np.cross(xyz[:, 1]-xyz[:, 0], xyz[:, 2]-xyz[:, 0])/(2*area[:, None])
        ports[name] = ix, surface, condition, area, trace, normal

    if not free.any():
        raise ValueError("mesh has no unconstrained edge, refine PEC domain")
    system = coo_matrix((np.concatenate(entries), (np.concatenate(rows), np.concatenate(cols))),
                        shape=(len(edges), len(edges))).tocsc()[free][:, free]
    try:
        factor = splu(system)
    except RuntimeError as exc:
        raise ValueError("singular edge system, check resonances and materials") from exc
    # Taking the anti-Hermitian part after assembly can cancel small losses.
    # Apply the same quadrature to the loss tensor separately.
    loss_mass = _elements(vertices, cells, loss)[-1]

    def run(*, current_A_m2=None, incident_V_m=None):
        current = (np.zeros((n, 3), complex) if current_A_m2 is None
                   else _phasors(current_A_m2, (n, 3)))
        rhs = np.zeros(len(edges), complex)
        load = 1j*omega*MU*volume[:, None] * np.einsum("bij,bj->bi", mean, current)
        np.add.at(rhs, index, load)
        incident = {} if incident_V_m is None else incident_V_m
        if not isinstance(incident, dict) or set(incident)-set(ports):
            raise ValueError("drive named admittance faces only")
        incoming = {}
        excitations = {}
        for name, data in incident.items():
            ix, _, y, area, trace, normal = ports[name]
            e = _phasors(data, (len(ix), 3))
            e -= normal*(normal*e).sum(axis=1, keepdims=True)
            incoming[name] = float(y/(2*MU*C)*(area[:, None]*abs(e)**2).sum())
            projection = area[:, None]*np.einsum("bij,bj->bi", trace, e)
            np.add.at(rhs, ix, -2j*k*y*projection)
            excitations[name] = projection
        if (current.any() or any(incoming.values())) and not rhs[free].any():
            raise ValueError("drive has no projection on free edges")
        voltage = np.zeros(len(edges), complex)
        voltage[free] = factor.solve(rhs[free])
        error = np.linalg.norm(system @ voltage[free] - rhs[free])
        norm = np.linalg.norm(rhs[free])
        u = voltage[index]
        field = np.einsum("bi,bij->bj", u, mean)
        magnetic = np.einsum("bi,bij,bkj->bk", u, curl, inverse_mu)/(1j*omega*MU)
        electric_W = 0.5*omega*EPS*_intensity(loss_mass, u)
        magnetic_W = 0.5*omega*MU*volume*_intensity(mu_loss, magnetic)
        absorption = electric_W + magnetic_W
        supplied = -0.5*volume*(current.conj()*field).sum(axis=1).real
        flux = {}
        for name, (ix, surface, y, *_) in ports.items():
            value = _intensity(surface, voltage[ix]).sum()
            if name in excitations:
                value -= 2*np.vdot(excitations[name], voltage[ix]).real
            flux[name] = float(y/(2*MU*C)*value + incoming.get(name, 0.))
        power = float(supplied.sum()) + sum(incoming.values())
        escape = sum(flux.values(), 0.)
        balance = float(power - escape - absorption.sum())
        relative = float(error/norm if norm else error)
        if not all(np.isfinite(x).all() for x in
                   (voltage, field, magnetic, absorption, supplied, power, escape, balance, relative)):
            raise ValueError("nonfinite edge solution or power")
        return dict(wavelength_nm=wavelength_nm, convention="peak exp(-i omega t)",
                    edges=edges.tolist(), edge_V=_pairs(voltage), free_edges=int(free.sum()),
                    field_V_m=_pairs(field), magnetic_A_m=_pairs(magnetic),
                    absorbed_W=absorption.tolist(), source_W=supplied.tolist(),
                    electric_W=electric_W.tolist(), magnetic_W=magnetic_W.tolist(),
                    absorber_W=np.where(artificial, absorption, 0).tolist(),
                    physical_W=np.where(artificial, 0, absorption).tolist(),
                    incident_W=incoming, boundary_W=flux, input_W=power,
                    escaped_W=escape, residual_W=balance, relative_residual=relative)
    return run
