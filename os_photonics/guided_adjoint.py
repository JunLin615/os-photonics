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
    return _adjoint(source=source, structure=structure, triangles=triangles,
                    conductivity_W_mK=conductivity_W_mK, bath_nodes=bath_nodes,
                    observe=observe, opd_weights=opd_weights)


def guided_modulation(*, source, structure, triangles, conductivity_W_mK, bath_nodes,
                      observe, opd_weights, capacity_J_m3K, frequencies_Hz, capacity,
                      steps_per_cycle=None, inertia=None, first_mode=False, mode_rank=None, mode_band=None,
                      band_drive=None, field_power_W=None):
    """Return complex reflected OPD sensitivities for exp(+i Omega t).

    Real and imaginary parts are separate signed sensitivity meshes.
    Optional inertia uses consistent mass and Rayleigh damping.
    first_mode also returns the isolated lowest mechanical contribution.
    mode_rank selects a single isolated mechanical mode by one-based rank
    instead, including its mass-normalized front shape and probe response.
    mode_band=(lo, hi) returns the combined contribution of an inclusive
    range of ranks. The range must contain whole eigenvalue clusters.
    band_drive projects specified real surface loads onto the modal band
    and aligns the factors to full-mesh landmark shapes.
    field_power_W in observe order requests whole-mesh forward temperature
    and mechanical adjoint fields as [real, imaginary] lists.
    steps_per_cycle selects the end-step
    backward Euler response instead of continuous-time thermal storage.
    """
    from math import pi, sin

    if (not _vector(capacity_J_m3K, len(structure["materials"])) or not capacity_J_m3K
            or min(capacity_J_m3K) <= 0 or capacity not in ("lumped", "consistent")
            or not isinstance(frequencies_Hz, (list, tuple)) or not frequencies_Hz
            or any(not _finite(f) or f < 0 for f in frequencies_Hz)
            or (steps_per_cycle is not None and
                (type(steps_per_cycle) is not int or steps_per_cycle < 3))):
        raise ValueError("need positive capacities, storage rule and nonnegative frequencies")
    if field_power_W is not None and not _vector(field_power_W, len(observe)):
        raise ValueError("supply nodal power in observation order")
    if type(first_mode) is not bool or (first_mode and inertia is None):
        raise ValueError("first_mode requires mechanical inertia and a boolean flag")
    if mode_rank is not None and (type(mode_rank) is not int or mode_rank < 1
                                  or first_mode or inertia is None):
        raise ValueError("mode_rank requires inertia, a positive integer and first_mode=False")
    if mode_band is not None:
        if (not isinstance(mode_band, (list, tuple)) or len(mode_band) != 2
                or any(type(r) is not int for r in mode_band) or not 1 <= mode_band[0] <= mode_band[1]
                or first_mode or mode_rank is not None or inertia is None):
            raise ValueError("mode_band requires inertia and an exclusive positive rank interval")
    if band_drive is not None:
        if (not mode_band or not isinstance(band_drive, dict)
                or set(band_drive) != {"power_W", "force_z_N", "landmarks"}
                or not _vector(band_drive["power_W"], len(observe))
                or not _vector(band_drive["force_z_N"], len(observe))
                or not isinstance(band_drive["landmarks"], (list, tuple))
                or len(band_drive["landmarks"]) != mode_band[1]-mode_band[0]+1
                or any(not _vector(v, len(structure["nodes_m"])) for v in band_drive["landmarks"])):
            raise ValueError("band_drive needs power, axial force and one landmark per rank")
    if inertia is not None:
        if (set(inertia) != {"density_kg_m3", "mass_per_s", "stiffness_s"}
                or not _vector(inertia["density_kg_m3"], len(structure["materials"]))
                or min(inertia["density_kg_m3"]) <= 0
                or not all(_finite(inertia[k]) and inertia[k] >= 0
                           for k in ("mass_per_s", "stiffness_s"))):
            raise ValueError("need positive densities and nonnegative Rayleigh coefficients")

    def shift(f):
        if steps_per_cycle is None:
            return 2j*pi*f
        theta = 2*pi/steps_per_cycle
        return f*steps_per_cycle*complex(2*sin(theta/2)**2, sin(theta))

    dynamic = (capacity_J_m3K, capacity, [(f, shift(f)) for f in frequencies_Hz],
               inertia, first_mode, mode_rank, mode_band, band_drive, field_power_W)
    rows, kernel = _adjoint(source=source, structure=structure, triangles=triangles,
                            conductivity_W_mK=conductivity_W_mK, bath_nodes=bath_nodes,
                            observe=observe, opd_weights=opd_weights, dynamic=dynamic)
    result = dict(capacity=capacity, steps_per_cycle=steps_per_cycle, inertia=inertia,
                  convention="exp(+i Omega t)", rows=rows)
    if first_mode:
        result["first_thermal_numerator_m_per_K_s2"] = kernel
    if mode_rank is not None:
        result["modal_thermal_numerator_m_per_K_s2"] = kernel
    return result


def _adjoint(*, source, structure, triangles, conductivity_W_mK, bath_nodes,
             observe, opd_weights, dynamic=None):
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

    def operator(components, constrained):
        if len(set(labels[constrained])) != count:
            raise ValueError("each body needs axial and thermal anchoring")
        free = np.ones(n, bool)
        free[constrained] = False
        blocks = (grad*components[:, None, :]) @ grad.transpose(0, 2, 1)
        data = (blocks*volume[:, None, None]).ravel()
        matrix = coo_matrix((data, (rows, columns)), shape=(n, n)).tocsr()
        return matrix, free

    def solve(matrix, free, rhs):
        solution = np.zeros(n, dtype=matrix.dtype)
        if free.any():
            solution[free] = spsolve(matrix[free][:, free], rhs[free])
        if not np.isfinite(solution).all():
            raise ValueError("nonfinite adjoint")
        return solution

    probe = np.zeros(n)
    probe[list(observe)] = 2*np.asarray(opd_weights, float)
    axial = [i//3 for i in fixed if i % 3 == 2]
    K, movable = operator(np.asarray(stiffness)[list(ids)], axial)
    H, free = operator(np.asarray(conductivity_W_mK)[ids, None], list(bath_nodes))

    def cell_kernel(force):
        # Each linear shape integrates to a quarter of the cell volume.
        strain = np.sum(force[conn]*grad[:, :, 2], axis=1)
        return strain*np.asarray(expansion)[list(ids)]*volume

    def coupling(force):
        values = cell_kernel(force)/4
        rhs = np.zeros(n, dtype=values.dtype)
        np.add.at(rhs, conn.ravel(), np.repeat(values, 4))
        return rhs

    def grid(h, f):
        return dict(sensor, heat_per_W=h[list(observe)].tolist(),
                    force_per_N=[[0, 0, float(f[i])] for i in observe])

    if dynamic is None:
        force = solve(K, movable, probe)
        return grid(solve(H, free, coupling(force)), force)

    def storage(densities, lumped=False):
        base = np.eye(4)/4 if lumped else (np.eye(4)+1)/20
        data = ((volume*np.asarray(densities)[list(ids)])[:, None, None]*base).ravel()
        return coo_matrix((data, (rows, columns)), shape=(n, n)).tocsr()

    capacities, rule, frequencies, inertia, first_mode, mode_rank, mode_band, band_drive, field_power_W = dynamic
    C = storage(capacities, rule == "lumped")
    if inertia is None:
        force = solve(K, movable, probe)
        rhs = coupling(force)
    else:
        M = storage(inertia["density_kg_m3"])
        D = inertia["mass_per_s"]*M+inertia["stiffness_s"]*K
    if first_mode or mode_rank or mode_band:
        from scipy.sparse.linalg import eigsh

        size = movable.sum()
        if not size:
            raise ValueError("no movable axial degrees of freedom")
        k, m = (x[movable][:, movable] for x in (K, M))
        low, rank = mode_band or (mode_rank or 1, mode_rank or 1)
        if rank > size:
            raise ValueError("requested rank exceeds the number of movable axial degrees of freedom")
        if size <= rank+1:
            from scipy.linalg import eigh
            lam, vectors = eigh(k.toarray(), m.toarray())
        else:
            lam, vectors = eigsh(k, k=rank+1, M=m, sigma=0, which="LM",
                                 v0=np.random.default_rng(0).normal(size=size))
        if (not np.isfinite(lam).all() or lam[0] <= 0 or
                any(lam[j]-lam[j-1] <= 1e-9*lam[j] for j in (low-1, rank) if 0 < j < len(lam))):
            raise ValueError("need an isolated positive mode or complete group")
        eigenvalues = lam[low-1:rank]
        basis = np.zeros((n, len(eigenvalues)))
        basis[movable] = vectors[:, low-1:rank]
        if mode_band:
            if band_drive is not None:
                from .guided_subspace import alignment

                landmarks = np.asarray(band_drive["landmarks"], float).T
                rotation, cosines = alignment(basis[movable], m, landmarks[movable])
                power = np.zeros(n)
                power[list(observe)] = band_drive["power_W"]
                pressure = np.asarray(band_drive["force_z_N"]) @ basis[list(observe)]
                thermal = np.array([cell_kernel(v) for v in basis.T])
            projections = probe @ basis
            decays = inertia["mass_per_s"]+inertia["stiffness_s"]*eigenvalues
        else:
            eigenvalue = eigenvalues[0]
            shape = basis[:, 0]
            if shape[np.argmax(abs(shape))] < 0:
                shape *= -1
            numerator = shape*(probe @ shape)
            modal_rhs = coupling(numerator)
            decay = inertia["mass_per_s"]+inertia["stiffness_s"]*eigenvalue
    results = []
    for frequency, shift in frequencies:
        # The mechanical dynamic stiffness is complex symmetric. Apply
        # its ordinary transpose, preserving the delay of the phasor.
        if inertia is not None:
            omega = 2*np.pi*frequency
            force = solve(K-omega**2*M+1j*omega*D, movable, probe)
            rhs = coupling(force)
        heat = solve(H+shift*C, free, rhs)
        results.append(dict(frequency_Hz=frequency, shift_per_s=[shift.real, shift.imag],
                            real=grid(heat.real, force.real), imag=grid(heat.imag, force.imag)))
        if field_power_W is not None:
            nodal = np.zeros(n)
            nodal[list(observe)] = field_power_W
            temperature = solve(H+shift*C, free, nodal)
            results[-1]["fields"] = dict(
                temperature_K=[temperature.real.tolist(), temperature.imag.tolist()],
                axial_adjoint_m_N=[force.real.tolist(), force.imag.tolist()])
        if mode_band:
            denominators = eigenvalues-omega**2+1j*omega*decays
            if np.any(denominators == 0):
                raise ValueError("singular modal response")
            # Sum mechanical responses before solving for the thermal adjoint.
            band_force = basis @ (projections/denominators)
            band_heat = solve(H+shift*C, free, coupling(band_force))
            results[-1]["band"] = dict(
                ranks=list(range(low, rank+1)),
                natural_Hz=(np.sqrt(eigenvalues)/(2*np.pi)).tolist(),
                denominator_per_s2=[[float(d.real), float(d.imag)] for d in denominators],
                real=grid(band_heat.real, band_force.real),
                imag=grid(band_heat.imag, band_force.imag))
            if band_drive is not None:
                temperature = solve(H+shift*C, free, power)
                loads = np.column_stack((thermal @ temperature[conn].mean(axis=1), pressure))
                aligned = rotation.T @ loads
                matrix = rotation.T @ (denominators[:, None]*rotation)
                results[-1]["band"]["drive"] = dict(
                    principal_cosines=cosines.tolist(),
                    readout_per_sqrt_kg=(projections @ rotation).tolist(),
                    load_N_per_sqrt_kg=[aligned.real.tolist(), aligned.imag.tolist()],
                    matrix_per_s2=[matrix.real.tolist(), matrix.imag.tolist()])
        if first_mode or mode_rank:
            denominator = eigenvalue-omega**2+1j*omega*decay
            modal_force = numerator/denominator
            modal_heat = solve(H+shift*C, free, modal_rhs.astype(complex))/denominator
            mode = dict(
                natural_Hz=float(np.sqrt(eigenvalue)/(2*np.pi)),
                denominator_per_s2=[float(denominator.real), float(denominator.imag)],
                real=grid(modal_heat.real, modal_force.real),
                imag=grid(modal_heat.imag, modal_force.imag))
            if mode_rank is not None:
                mode.update(rank=rank, front_shape_per_sqrt_kg=shape[list(observe)].tolist(),
                            readout_per_sqrt_kg=float(probe @ shape))
            results[-1]["first_mode" if first_mode else "mode"] = mode
    return results, cell_kernel(numerator).tolist() if first_mode or mode_rank else None
