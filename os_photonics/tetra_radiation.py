"""Vacuum surface equivalence from closed triangulated traces, exp(-i omega t)."""
from itertools import combinations
import math

from . import tetra_mesh
from .tetra_wave import _elements, _pairs, _phasors, _positive
from .yee3d import C, MU


def solve(*, mesh, wave, points_nm=(), directions=(), regions=None):
    """Take interior traces on the outward boundary of a union of regions."""
    import numpy as np
    mesh = tetra_mesh.validate(mesh)
    labels = mesh["regions"]
    chosen = set(labels) if regions is None else set(regions)
    if not chosen or chosen-set(labels):
        raise ValueError("supply nonempty region selection within the mesh")
    exterior = {}
    edges = set()
    for i, (cell, label) in enumerate(zip(mesh["tetrahedra"], labels)):
        edges.update(combinations(sorted(cell), 2))
        if label not in chosen:
            continue
        a, b, c, d = cell
        for face in ((b,c,d), (a,d,c), (a,b,d), (a,c,b)):
            key = tuple(sorted(face))
            if key in exterior:
                del exterior[key]
            else:
                exterior[key] = (face, i)
    if sorted(edges) != list(map(tuple, wave["edges"])):
        raise ValueError("mesh and field edge tables differ")
    lookup = dict(zip(sorted(edges), _phasors(wave["edge_V"], (len(edges),))))
    faces, cells = zip(*exterior.values())
    xyz = np.asarray(mesh["vertices_nm"])
    lines, _, mean, _, _ = _elements(xyz*1e-9, faces)
    u = np.array([[lookup[tuple(edge)] for edge in row] for row in lines])
    e = np.einsum("bi,bij->bj", u, mean)
    h = _phasors(wave["magnetic_A_m"], (len(labels), 3))[list(cells)]
    return project(triangles_nm=xyz[list(faces)], wavelength_nm=wave["wavelength_nm"],
                   field_V_m=_pairs(e), magnetic_A_m=_pairs(h), points_nm=points_nm,
                   directions=directions)


def project(*, triangles_nm, wavelength_nm, field_V_m, magnetic_A_m,
            points_nm=(), directions=()):
    """Integrate caller-supplied outward closed-surface centroid samples."""
    import numpy as np

    def vectors(rows):
        v = np.asarray(rows)
        if v.shape == (0,):
            return np.empty((0, 3))
        if (v.shape != (len(rows), 3) or v.dtype.kind not in "fiu"
                or not np.isfinite(v).all()):
            raise ValueError("supply finite xyz triples")
        return v.astype(float)

    tri = np.asarray(triangles_nm)
    if (tri.ndim != 3 or tri.shape[1:] != (3, 3) or not len(tri)
            or tri.dtype.kind not in "fiu" or not np.isfinite(tri).all()
            or not _positive(wavelength_nm)):
        raise ValueError("expected oriented triangles and positive vacuum wavelength")
    tri = tri*1e-9
    area = np.cross(tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0])/2
    if not np.linalg.norm(area, axis=1).all():
        raise ValueError("zero area face")
    center = tri.mean(axis=1)
    radius = np.linalg.norm(tri-center[:, None], axis=2).max(axis=1)
    z = MU*C
    k = math.tau/(wavelength_nm*1e-9)
    # Equivalent electric and magnetic currents, scaled to common units.
    j = z*np.cross(area, _phasors(magnetic_A_m, center.shape))
    m = -np.cross(area, _phasors(field_V_m, center.shape))
    near, far = [], []

    def integrate(unit, q, green):
        # q=i/(kr), with q=0 in the far field.
        def field(a, b):
            axial = unit*(unit*a).sum(axis=1, keepdims=True)
            term = ((1+q+q*q)*a - (1+3*q+3*q*q)*axial - (1+q)*np.cross(unit, b))
            return 1j*k*(green*term).sum(axis=0)
        e, h = field(j, m), field(m, -j)/z
        if not np.isfinite([e, h]).all():
            raise ValueError("nonfinite radiation field")
        return e, h

    for point in vectors(points_nm):
        delta = point*1e-9-center
        r = np.linalg.norm(delta, axis=1, keepdims=True)
        if (r[:, 0] <= radius).any():
            raise ValueError("observation too close to a face for centroid integration")
        e, h = integrate(delta/r, 1j/(k*r), np.exp(1j*k*r)/(4*math.pi*r))
        near.append(dict(point_nm=point.tolist(), field_V_m=_pairs(e), magnetic_A_m=_pairs(h)))
    for axis in vectors(directions):
        length = np.linalg.norm(axis)
        if not length or not math.isfinite(length):
            raise ValueError("expected nonzero direction")
        unit = axis/length
        e, h = integrate(unit, 0, np.exp(-1j*k*(center@unit))[:, None]/(4*math.pi))
        far.append(dict(direction=unit.tolist(), field_V=_pairs(e), magnetic_A=_pairs(h),
                        W_sr=float(np.vdot(e, e).real/(2*z))))
    return dict(wavelength_nm=wavelength_nm, triangles=len(tri), near=near, far=far)
