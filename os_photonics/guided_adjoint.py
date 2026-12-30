"""Two scalar adjoint solves for a transversely constrained reflected readout."""
from collections import Counter
from itertools import combinations

from .film_loads import _finite, _vector
from .patch_loads import _surface


def guided_adjoint(*, source, structure, triangles, conductivity_W_mK, bath_nodes,
                   observe, opd_weights):
    """Return nodal differential path sensitivities on the front plane.

    The readout is twice the weighted sum of front axial displacements.
    Supply the same fixed constraints and heat bath as the forward model.
    Only the loaded triangles carry variable forces and absorbed powers.
    """
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.sparse.linalg import spsolve

    allowed = {"frame", "nodes_m", "tetrahedra", "materials", "material_ids", "fixed", "order"}
    if (set(structure)-allowed or structure["frame"] != "bench" or structure.get("order", 1) != 1
            or not isinstance(source, str) or not source.strip()):
        raise ValueError("expected named unloaded linear bench model")
    nodes, cells = structure["nodes_m"], structure["tetrahedra"]
    n = len(nodes)
    if not n or not all(_vector(x, 3) for x in nodes):
        raise ValueError("need finite bench nodes")

    def indices(items, size):
        return all(type(i) is int and 0 <= i < size for i in items)

    fixed = structure["fixed"]
    if (not indices(fixed, 3*n) or not indices(bath_nodes, n)
            or not {3*i+j for i in range(n) for j in (0, 1)} <= set(fixed)):
        raise ValueError("fix both transverse directions throughout and supply bath indices")
    if (not cells or any(len(c) != 4 or not indices(c, n) for c in cells)
            or len({tuple(sorted(c)) for c in cells}) != len(cells)):
        raise ValueError("need distinct linear tetrahedra")
    materials, ids = structure["materials"], structure["material_ids"]
    if (not indices(ids, len(materials)) or len(ids) != len(cells)
            or not _vector(conductivity_W_mK, len(materials)) or min(conductivity_W_mK) <= 0):
        raise ValueError("need conductivity and material index for every region")
    stiffness, expansion = [], []
    for material in materials:
        if set(material) != {"E_Pa", "nu", "alpha_per_K"} or not all(map(_finite, material.values())):
            raise ValueError("provide constant isotropic E_Pa, nu and alpha_per_K")
        E, nu = material["E_Pa"], material["nu"]
        if E <= 0 or not -1 < nu < .5:
            raise ValueError("invalid isotropic elasticity")
        mu = E/(2*(1+nu))
        stiffness.append([mu, mu, 2*mu*(1-nu)/(1-2*nu)])
        expansion.append(E*material["alpha_per_K"]/(1-2*nu))

    counts = Counter(face for c in cells for face in combinations(sorted(c), 3))
    if (any(k > 2 for k in counts.values()) or not indices(observe, n) or len(set(observe)) != len(observe)
            or not _vector(opd_weights, len(observe)) or any(not indices(t, n) for t in triangles)
            or set(observe) != {i for t in triangles for i in t}
            or any(counts[tuple(sorted(t))] != 1 for t in triangles)):
        raise ValueError("observe each vertex of the exterior loaded triangles once")
    local = {v: i for i, v in enumerate(observe)}
    sensor = dict(frame="bench", source=source, unit="m", nodes_m=[nodes[i] for i in observe],
                  triangles=[[local[i] for i in t] for t in triangles])
    _surface(sensor, "sensor")
    if any(v[2] < sensor["nodes_m"][0][2] for v in nodes):
        raise ValueError("front must be the lowest z plane")

    conn = np.asarray(cells, int)
    points = np.asarray(nodes, float)[conn]
    edges = points[:, 1:]-points[:, :1]
    if np.any(np.linalg.matrix_rank(edges) != 3):
        raise ValueError("degenerate tetrahedron")
    volume = abs(np.linalg.det(edges))/6
    grad = np.linalg.inv(edges).transpose(0, 2, 1)
    grad = np.concatenate((-grad.sum(axis=1, keepdims=True), grad), axis=1)
    rows, columns = np.repeat(conn, 4, axis=1).ravel(), np.tile(conn, (1, 4)).ravel()
    graph = coo_matrix((np.ones(len(rows)), (rows, columns)), shape=(n, n))
    count, labels = connected_components(graph, directed=False)

    def solve(components, constrained, rhs):
        if len(set(labels[constrained])) != count:
            raise ValueError("each body needs axial and thermal anchoring")
        free = np.ones(n, bool)
        free[constrained] = False
        blocks = (grad*components[:, None, :]) @ grad.transpose(0, 2, 1)
        data = (blocks*volume[:, None, None]).ravel()
        matrix = coo_matrix((data, (rows, columns)), shape=(n, n)).tocsr()
        solution = np.zeros(n)
        if free.any():
            solution[free] = spsolve(matrix[free][:, free], rhs[free])
        if not np.isfinite(solution).all():
            raise ValueError("nonfinite adjoint")
        return solution

    probe = np.zeros(n)
    probe[list(observe)] = 2*np.asarray(opd_weights, float)
    axial = [i//3 for i in fixed if i % 3 == 2]
    force = solve(np.asarray(stiffness)[list(ids)], axial, probe)
    # Transpose of thermal virtual work. Linear temperature averages
    # exactly over each cell, with one quarter at each vertex.
    strain = np.sum(force[conn]*grad[:, :, 2], axis=1)
    coupling = strain*np.asarray(expansion)[list(ids)]*volume/4
    rhs = np.bincount(conn.ravel(), np.repeat(coupling, 4), minlength=n)
    heat = solve(np.asarray(conductivity_W_mK)[ids, None], list(bath_nodes), rhs)
    return dict(sensor, heat_per_W=heat[list(observe)].tolist(),
                force_per_N=[[0, 0, float(force[i])] for i in observe])
