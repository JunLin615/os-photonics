"""Steady conduction on a validated tetrahedral optical mesh (SI except coordinates)."""
from math import fsum, isfinite
from warnings import catch_warnings, simplefilter


def _positive(x):
    return type(x) in (float, int) and isfinite(x) and x > 0


def solve(*, mesh, conductivity_W_mK, absorbed_W, boundaries, previous_K=None,
          capacity_J_K=None, dt_s=None):
    """Solve continuous P1 conduction with constant per-cell tensors and heat.

    Supply one nonnegative total power per tetrahedron. Every exterior group
    needs {} (insulated), temperature_K or ambient_K with h_W_m2K.
    See docs/tetra_heat.md for assumptions and sign conventions.
    """
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.sparse.linalg import MatrixRankWarning, spsolve

    xyz = np.asarray(mesh["vertices_nm"], dtype=float)*1e-9
    t = np.asarray(mesh["tetrahedra"], dtype=int)
    n, m = len(xyz), len(t)
    faces = mesh["boundaries"]
    if set(faces) != set(boundaries):
        raise ValueError("specify thermal conditions for exactly the exterior groups")
    power = np.asarray(absorbed_W)
    if (power.shape != (m,) or power.dtype.kind not in "iuf" or
            not np.isfinite(power).all() or (power < 0).any()):
        raise ValueError("supply nonnegative absorbed W per tetrahedron")
    if len(conductivity_W_mK) != m:
        raise ValueError("supply one conductivity per tetrahedron")
    k = np.empty((m, 3, 3))
    for i, value in enumerate(conductivity_W_mK):
        if _positive(value):
            k[i] = np.eye(3)*value
            continue
        a = np.asarray(value)
        if (a.shape != (3, 3) or a.dtype.kind not in "iuf" or
                not np.isfinite(a).all() or not np.array_equal(a, a.T)):
            raise ValueError("use positive scalar or symmetric 3x3 conductivity")
        k[i] = a
    if (np.linalg.eigvalsh(k) <= 0).any():
        raise ValueError("conductivity must be positive definite")

    def assemble(indices, local):
        rows = np.broadcast_to(indices[:, :, None], local.shape)
        cols = np.broadcast_to(indices[:, None, :], local.shape)
        return coo_matrix((local.ravel(), (rows.ravel(), cols.ravel())),
                          shape=(n, n)).tocsr()

    # Gradients are rows in lab axes. Use relative coordinates for translation.
    edges = xyz[t[:, 1:]]-xyz[t[:, :1]]
    volume = abs(np.linalg.det(edges))/6
    if not np.all(volume > 0):
        raise ValueError("zero volume tetrahedron")
    grad = np.linalg.inv(edges).transpose(0, 2, 1)
    grad = np.concatenate((-grad.sum(axis=1, keepdims=True), grad), axis=1)
    stiffness = assemble(t, volume[:, None, None]*(grad@k@grad.transpose(0, 2, 1)))
    count, labels = connected_components(stiffness, directed=False)
    reference = np.full(count, np.nan)
    fixed = np.full(n, np.nan)
    convection = {}
    for name, group in faces.items():
        bc = boundaries[name]
        if bc == {}:
            continue
        tri = np.asarray(group, dtype=int)
        ids = np.unique(tri)
        if set(bc) == {"temperature_K"} and _positive(bc["temperature_K"]):
            T = bc["temperature_K"]
            if np.any(np.isfinite(fixed[ids]) & (fixed[ids] != T)):
                raise ValueError("incompatible fixed temperatures at shared node")
            fixed[ids] = T
        elif (set(bc) == {"ambient_K", "h_W_m2K"} and
              _positive(bc["ambient_K"]) and _positive(bc["h_W_m2K"])):
            T = bc["ambient_K"]
            d = xyz[tri[:, 1:]]-xyz[tri[:, :1]]
            hA = bc["h_W_m2K"]*np.linalg.norm(np.cross(d[:, 0], d[:, 1]), axis=1)/2
            convection[name] = tri, hA, T
            stiffness += assemble(tri, hA[:, None, None]*(np.eye(3)+1)/12)
        else:
            raise ValueError("invalid steady thermal boundary")
        reference[labels[ids]] = T
    transient = any(x is not None for x in (previous_K, capacity_J_K, dt_s))
    if transient:
        from scipy.sparse import diags
        if not _positive(dt_s):
            raise ValueError("positive time step required")
        previous, capacity = map(np.asarray, (previous_K, capacity_J_K))
        for a, size in ((previous, n), (capacity, m)):
            if (a.shape != (size,) or a.dtype.kind not in "iuf" or
                    not np.isfinite(a).all() or (a <= 0).any()):
                raise ValueError("positive nodal temperatures and per-cell J/K required")
        mass = np.zeros(n)
        np.add.at(mass, t, capacity[:, None]/4)
        if (mass <= 0).any():
            raise ValueError("unconnected node")
        reference[np.isnan(reference)] = previous[0]
    if np.isnan(reference).any():
        raise ValueError("every component needs fixed temperature or convection")

    # Shift temperatures independently per connected body to resolve small rises.
    base = reference[labels]
    load = np.zeros(n)
    np.add.at(load, t, power[:, None]/4)
    for tri, hA, T in convection.values():
        np.add.at(load, tri, hA[:, None]*(T-base[tri])/3)
    if transient:
        stiffness += diags(mass/dt_s)
        load += (mass/dt_s)*(previous-base)
    free = np.isnan(fixed)
    delta = np.where(free, 0., fixed-base)
    if free.any():
        with catch_warnings():
            simplefilter("error", MatrixRankWarning)
            delta[free] = spsolve(stiffness[free][:, free],
                                  (load-stiffness@delta)[free])
    temperature = delta+base
    if not np.isfinite(temperature).all() or np.any(temperature <= 0):
        raise ArithmeticError("unresolved nodal temperature")
    flux = -np.einsum("ijk,ilk,il->ij", k, grad, delta[t])
    reaction = load-stiffness@delta
    out = {name: fsum(hA*((base[tri]-T)+delta[tri]).mean(axis=1))
           for name, (tri, hA, T) in convection.items()}
    fixed_out = fsum(reaction[~free])
    total = fsum(power)
    if not np.isfinite(flux).all() or not np.isfinite(reaction).all():
        raise ArithmeticError("unresolved heat flux")
    stored = fsum(mass*(delta-(previous-base))) if transient else 0.
    return dict(**(dict(storage_J=stored) if transient else {}), status="computed", node_K=temperature.tolist(),
                cell_K=temperature[t].mean(axis=1).tolist(), flux_W_m2=flux.tolist(),
                absorbed_W=total, fixed_out_W=fixed_out, convection_out_W=out,
                residual_W=total-fixed_out-fsum(out.values())-(stored/dt_s if transient else 0.),
                max_free_residual_W=float(np.max(abs(reaction[free]), initial=0.)))
