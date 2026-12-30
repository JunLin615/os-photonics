"""Integrate independent linear heat flux and traction on a planar receiver."""
from fractions import Fraction
from math import inf, nextafter

from .film_loads import _finite, _vector
from .pupil_overlap import _coverage, _geometry, _orient, _pairs
from .triangle_pupil import _faces


def _surface(spec, name, normal=None):
    if spec["frame"] != "bench":
        raise ValueError("use a common registered bench frame")
    nodes = spec["nodes_m"]
    faces = list(_faces(nodes, spec["triangles"]))
    if normal is not None and any(edges[-1]*normal <= 0 for _, _, edges in faces):
        raise ValueError("receiver winding must match normal_z")
    return _geometry(faces, range(len(nodes)), name)


def _cross(a, b):
    return [a[j]*b[k]-a[k]*b[j] for j, k in ((1, 2), (2, 0), (0, 1))]


def _upper(value):
    rounded = float(value)
    return nextafter(rounded, inf) if rounded < value else rounded


def _ledger(mesh, mass, positions, flux, traction):
    power, force, moment, first = 0, [0]*3, [0]*3, [0]*3
    force_limit = moment_limit = first_limit = 0
    for (_, _, ids), matrix in zip(mesh, mass):
        for i, row in zip(ids, matrix):
            for j, w in zip(ids, row):
                if w < 0:
                    raise ValueError("negative integrated shape product")
                if not w:
                    continue
                power += w*flux[j]
                tor = _cross(positions[i], traction[j])
                for k in range(3):
                    first[k] += w*positions[i][k]*flux[j]
                    first_limit += w*abs(positions[i][k])*flux[j]
                    force[k] += w*traction[j][k]
                    moment[k] += w*tor[k]
                    force_limit += w*abs(traction[j][k])
                    moment_limit += w*abs(tor[k])
    return dict(power_W=float(power), power_upper_W=_upper(power),
                power_moment_W_m=list(map(float, first)),
                power_moment_norm_bound_W_m=_upper(first_limit),
                force_N=list(map(float, force)), moment_Nm=list(map(float, moment)),
                force_norm_bound_N=_upper(force_limit), moment_norm_bound_Nm=_upper(moment_limit))


def _shapes(triangle, p):
    a, b, c = triangle
    det = _orient(a, b, c)
    return [_orient(b, c, p)/det, _orient(c, a, p)/det, _orient(a, b, p)/det]


def _reference(tri, area, src, dst, flux, traction, nodal):
    # Integrate linear field × receiver basis directly from the three
    # vertices. This path does not use the point rule or a projected hit.
    source_shape = [_shapes(src[0], p) for p in tri]
    target_shape = [_shapes(dst[0], p) for p in tri]
    for i, u in zip(src[2], zip(*source_shape)):
        for j, v in zip(dst[2], zip(*target_shape)):
            weight = area*(sum(u)*sum(v)+sum(x*y for x, y in zip(u, v)))/12
            nodal[j][0] += weight*flux[i]
            for k in range(3):
                nodal[j][1+k] += weight*traction[i][k]


def patch_loads(*, source, footprint, receiver, flux_W_m2, traction_Pa, normal_z, origin_m):
    """Return covered point contracts and independent uncovered integrals."""
    if not isinstance(source, str) or not source.strip() or not _vector(origin_m, 3):
        raise ValueError("supply source and moment origin")
    if not _finite(normal_z) or normal_z not in (-1, 1):
        raise ValueError("expected receiver normal_z of +1 or -1")
    left, z = _surface(footprint, "footprint")
    right, zb = _surface(receiver, "receiver", normal_z)
    if z != zb:
        raise ValueError("expected coplanar patches")
    nodes = footprint["nodes_m"]
    if (len(flux_W_m2) != len(nodes) or len(traction_Pa) != len(nodes)
            or any(not _finite(q) or q < 0 for q in flux_W_m2)
            or not all(_vector(f, 3) for f in traction_Pa)):
        raise ValueError("supply nonnegative flux and vector traction per source node")
    flux = list(map(Fraction, flux_W_m2))
    traction = [list(map(Fraction, f)) for f in traction_Pa]
    positions = [[Fraction(x)-Fraction(o) for x, o in zip(p, origin_m)] for p in nodes]
    ca, cb = [0]*len(left), [0]*len(right)
    nodal = [[0]*4 for _ in receiver["nodes_m"]]
    covered = [[[0]*3 for _ in range(3)] for face in left]
    missing = [[[_orient(*xy)*(1+(i == j))/24 for j in range(3)] for i in range(3)]
               for xy, _, _ in left]
    points, powers, forces, face_ids = [], [], [], []
    for i, j, poly in _pairs(left, right):
        xy, _, ids = left[i]
        for k in range(2, len(poly)):
            tri = (poly[0], poly[k-1], poly[k])
            area = _orient(*tri)/2
            _reference(tri, area, left[i], right[j], flux, traction, nodal)
            ca[i] += area
            cb[j] += area
            # A three-point rule integrates both source times target
            # shapes and the source shape products used for the ledger.
            for vertex in tri:
                p = tuple((sum(axis)+3*x)/6 for axis, x in zip(zip(*tri), vertex))
                shape = _shapes(xy, p)
                weights = [area*t/3 for t in shape]
                points.append([float(p[0]), float(p[1]), z])
                powers.append(float(sum(w*flux[m] for w, m in zip(weights, ids))))
                forces.append([float(sum(w*traction[m][d] for w, m in zip(weights, ids)))
                               for d in range(3)])
                face_ids.append(j)
                for r, w in enumerate(weights):
                    for s, t in enumerate(shape):
                        covered[i][r][s] += w*t
                        missing[i][r][s] -= w*t
    footprint_info, receiver_info = _coverage(left, ca), _coverage(right, cb)
    mapped = _ledger(left, covered, positions, flux, traction)
    omitted = _ledger(left, missing, positions, flux, traction)
    status = "partial" if footprint_info["uncovered_faces"] else "full"
    loads = None
    if points:
        base = dict(frame="bench", source=source, points_m=points)
        loads = dict(heat=dict(base, power_W=powers, total_W=mapped["power_W"]),
                     force=dict(base, forces_N=forces),
                     target_normals=[[0, 0, normal_z] for _ in points])
    return dict(status=status if points else "disjoint", frame="bench", source=source,
                origin_m=origin_m, footprint=footprint_info, receiver=receiver_info,
                mapped=mapped, unmapped=omitted, covered_loads=loads, receiver_faces=face_ids,
                nodal_reference=dict(nodal_power_W=[float(row[0]) for row in nodal],
                                     loads_N=[list(map(float, row[1:])) for row in nodal]))
