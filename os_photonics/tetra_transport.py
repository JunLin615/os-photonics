"""Conservative cell-centred charge diffusion on labelled tetrahedra."""
from itertools import combinations
import math

from . import tetra_mesh


def _vector(values, n):
    import numpy as np
    a = np.asarray(values)
    if (a.shape != (n,) or a.dtype.kind not in "fiu" or
            not np.isfinite(a).all() or (a < 0).any()):
        raise ValueError("expected finite nonnegative values per tetrahedron")
    return a.astype(float)


def prepare(*, mesh, diffusivity_m2_s, contacts_m_s, recombination_s, dt_s, drift=None):
    """Factor one backward Euler operator. Return a callable for arbitrary initial Q and G."""
    import numpy as np
    from scipy.sparse import coo_matrix, diags
    from scipy.sparse.linalg import splu

    mesh = tetra_mesh.validate(mesh)
    dt = tetra_mesh._number(dt_s)
    if dt <= 0 or (recombination_s is not None and tetra_mesh._number(recombination_s) <= 0):
        raise ValueError("positive timestep and positive or null recombination lifetime required")
    decay = 0. if recombination_s is None else 1/recombination_s
    if (not isinstance(contacts_m_s, dict) or contacts_m_s.keys()-mesh["boundaries"].keys()
            or any(tetra_mesh._number(v)<0 for v in contacts_m_s.values())):
        raise ValueError("use nonnegative contact speeds on named exterior boundaries")
    points = np.asarray(mesh["vertices_nm"])*1e-9
    cells = mesh["tetrahedra"]
    n = len(cells)
    d = _vector(diffusivity_m2_s,n)
    xyz = points[cells]
    volume = abs(np.linalg.det(xyz[:,1:]-xyz[:,:1]))/6
    if (volume <= 0).any() or not np.isfinite(volume).all():
        raise ValueError("invalid SI volumes")
    velocity = np.zeros((n,3))
    if drift is not None:
        potential = None
        if "potential_V" in drift:
            potential = np.asarray(drift["potential_V"])
            if ("field_V_m" in drift or potential.shape!=(n,) or potential.dtype.kind not in "fiu"
                    or not np.isfinite(potential).all()):
                raise ValueError("use either cell potentials or vector fields")
            potential = potential.astype(float)
            field = velocity
        else:
            field = np.asarray(drift["field_V_m"])
        mobility = _vector(drift["mobility_m2_Vs"],n)
        sign = tetra_mesh._number(drift["sign"])
        if (field.shape!=(n,3) or field.dtype.kind not in "fiu" or
                not np.isfinite(field).all() or sign not in (-1,1)):
            raise ValueError("require one finite field vector per cell and carrier sign ±1")
        velocity = sign*mobility[:,None]*field
    drift_rows,drift_cols,drift_values = [],[],[]
    owners = {}
    rows, cols, values = [], [], []

    def area(face):
        a,b,c = points[list(face)]
        return np.linalg.norm(np.cross(b-a,c-a))/2

    for i,cell in enumerate(cells):
        for face in combinations(sorted(cell),3):
            if face not in owners:
                owners[face] = i
                continue
            j = owners.pop(face)
            if drift is not None:
                # Upwind flux of unsigned charge. Orient area from i to j.
                a,b,c = points[list(face)]
                normal = np.cross(b-a,c-a)/2
                if normal @ (xyz[j].mean(axis=0)-xyz[i].mean(axis=0)) < 0:
                    normal = -normal
                flow = normal @ ((velocity[i]+velocity[j])/2)
                if potential is not None:
                    # Two-point normal field. Harmonic mobility blocks an insulating cell.
                    flow = 0.
                    if mobility[i] and mobility[j]:
                        flow = sign*(potential[i]-potential[j])*4*area(face)**2/(
                            3*(volume[i]/mobility[i]+volume[j]/mobility[j]))
                donor = i if flow>=0 else j
                drift_rows.extend((i,j))
                drift_cols.extend((donor,donor))
                drift_values.extend((flow,-flow))
            if d[i] and d[j]:
                # Normal distance from centroid to face = 3 V / (4 A).
                g = 4*area(face)**2/(3*(volume[i]/d[i]+volume[j]/d[j]))
                rows.extend((i,j,i,j))
                cols.extend((i,j,j,i))
                values.extend((g,g,-g,-g))
    diffusion = coo_matrix((values,(rows,cols)),shape=(n,n)).tocsc()
    advection = coo_matrix((drift_values,(drift_rows,drift_cols)),shape=(n,n)).tocsc()
    extraction = np.zeros(n)
    contacts = {}
    for name,speed in contacts_m_s.items():
        links = []
        for face in mesh["boundaries"][name]:
            i = owners[tuple(sorted(face))]
            g = speed*area(face)
            extraction[i] += g
            links.append((i,g))
        contacts[name] = links
    matrix = dt*(diffusion+advection) + diags(volume*(1+dt*decay)+dt*extraction)
    if not np.isfinite(matrix.data).all():
        raise ArithmeticError("nonfinite transport matrix")
    factor = splu(matrix.tocsc())

    def advance(*, previous_C, generated_A):
        old = _vector(previous_C,n)
        source = _vector(generated_A,n)
        rhs = old+dt*source
        density = factor.solve(rhs)
        if not np.isfinite(density).all() or (density<0).any():
            raise ArithmeticError("unresolved charge density")
        q = density*volume
        collected = extraction*density
        lost = decay*q
        outward = diffusion@density
        drift_out = advection@density
        residual = q-rhs+dt*(outward+drift_out+collected+lost)
        by_cell = {}
        for name,links in contacts.items():
            flux = np.zeros(n)
            for i,g in links:
                flux[i] += g*density[i]
            by_cell[name] = flux.tolist()
        return dict(contact_cells_A=by_cell, drift_out_A=drift_out.tolist(),
                    carrier_C=q.tolist(), collected_A=collected.tolist(),
                    recombined_A=lost.tolist(), diffusion_out_A=outward.tolist(),
                    contacts_A={name:math.fsum(g*density[i] for i,g in links)
                                for name,links in contacts.items()},
                    max_cell_residual_C=float(max(abs(residual))),
                    charge_residual_C=math.fsum(q-old)+dt*math.fsum(collected+lost-source))
    return advance


def step(*, mesh, diffusivity_m2_s, contacts_m_s, recombination_s, dt_s, previous_C, generated_A, drift=None):
    """Advance a single fixed-source interval independently of the optical solver."""
    return prepare(mesh=mesh, diffusivity_m2_s=diffusivity_m2_s, contacts_m_s=contacts_m_s,
                   recombination_s=recombination_s, dt_s=dt_s,drift=drift)(
                       previous_C=previous_C, generated_A=generated_A)
