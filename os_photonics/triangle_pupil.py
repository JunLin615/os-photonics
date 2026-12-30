"""Uniform planar pupils with continuous, piecewise linear optical path."""
from math import fsum, isfinite, sqrt


def _finite(x):
    return type(x) in (float, int) and isfinite(x)


def _faces(nodes_m, triangles):
    seen = set()
    plane = None
    for face in triangles:
        if (len(face) != 3 or any(type(i) is not int or not 0 <= i < len(nodes_m) for i in face)
                or len(set(face)) != 3 or tuple(sorted(face)) in seen):
            raise ValueError("expected distinct triangles with valid indices")
        seen.add(tuple(sorted(face)))
        vertices = [nodes_m[i] for i in face]
        for p in vertices:
            if len(p) != 3 or not all(map(_finite, p)):
                raise ValueError("expected finite bench triples")
            if plane is None:
                plane = p[2]
            if p[2] != plane:
                raise ValueError("expected a common xy plane")
        a, b, c = vertices
        ux, uy = b[0]-a[0], b[1]-a[1]
        vx, vy = c[0]-a[0], c[1]-a[1]
        det = ux*vy-uy*vx
        if not isfinite(det) or abs(det) <= 1e-12*(ux*ux+uy*uy+vx*vx+vy*vy):
            raise ValueError("degenerate or unresolved triangle")
        yield face, vertices, (ux, uy, vx, vy, det)
    if not seen:
        raise ValueError("empty pupil")


def pupil_rule(*, nodes_m, triangles):
    """Three interior samples per face for polynomial degree two."""
    points, areas = [], []
    for _, vertices, edges in _faces(nodes_m, triangles):
        a, b, c = vertices
        for p in vertices:
            points.append([fsum((a[j], b[j], c[j], 3*p[j]))/6 for j in (0, 1)]+[p[2]])
            areas.append(abs(edges[-1])/6)
    return dict(points_m=points, area_m2=areas)


def _field(*, nodes_m, triangles, observe, opd_m):
    if (len(observe) != len(opd_m) or not all(map(_finite, opd_m)) or
            any(type(i) is not int or not 0 <= i < len(nodes_m) for i in observe)
            or len(set(observe)) != len(observe)):
        raise ValueError("supply one finite optical path per observed node")
    data = dict(zip(observe, opd_m))
    faces = list(_faces(nodes_m, triangles))
    if any(i not in data for face, _, _ in faces for i in face):
        raise ValueError("missing pupil vertex path")
    return faces, data


def _metrics(nodes_m, triangles, data, areas):
    area = fsum(areas)

    # Center coordinates before accumulating products. For linear basis
    # functions the local mass matrix is A/12 times (I + 11ᵀ).
    def center(values):
        avg = fsum(w*fsum(values[i] for i in face) for w, face in zip(areas, triangles))/(3*area)
        return avg, {i: v-avg for i, v in values.items()}

    def product(u, v):
        def local(face):
            return (fsum(u[i] for i in face)*fsum(v[i] for i in face)
                    + fsum(u[i]*v[i] for i in face))
        return fsum(w*local(face) for w, face in zip(areas, triangles))/(12*area)

    ids = {i for face in triangles for i in face}
    anchor = nodes_m[triangles[0][0]]
    _, x = center({i: nodes_m[i][0]-anchor[0] for i in ids})
    _, y = center({i: nodes_m[i][1]-anchor[1] for i in ids})
    piston, z = center({i: data[i] for i in ids})
    xx, xy, yy = product(x, x), product(x, y), product(y, y)
    xz, yz = product(x, z), product(y, z)
    det = xx*yy-xy*xy
    report = dict(area_m2=area, piston_m=piston, piston_removed_rms_m=sqrt(product(z, z)))
    if det <= 1e-12*(xx+yy)**2:
        return dict(report, gradient=None, plane_removed_rms_m=None)
    gx, gy = (yy*xz-xy*yz)/det, (xx*yz-xy*xz)/det
    residual = {i: z[i]-gx*x[i]-gy*y[i] for i in ids}

    return dict(report, gradient=[gx, gy], plane_removed_rms_m=sqrt(product(residual, residual)))


def triangle_pupil(*, nodes_m, triangles, observe, opd_m, points_m=()):
    """Integrate plane-removed RMS and optionally sample the fixed OPD field."""
    faces, data = _field(nodes_m=nodes_m, triangles=triangles, observe=observe, opd_m=opd_m)
    areas = [abs(e[-1])/2 for _, _, e in faces]
    report = _metrics(nodes_m, [face for face, _, _ in faces], data, areas)
    if report["gradient"] is None:
        raise ValueError("unresolved pupil span")
    anchor = faces[0][1][0]
    samples = []
    for p in points_m:
        if len(p) != 3 or not all(map(_finite, p)) or p[2] != anchor[2]:
            raise ValueError("expected sample on the pupil plane")
        hits = []
        for face, (a, b, c), (ux, uy, vx, vy, d) in faces:
            dx, dy = p[0]-a[0], p[1]-a[1]
            v, w = (dx*vy-dy*vx)/d, (ux*dy-uy*dx)/d
            weights = (1-v-w, v, w)
            if min(weights) >= -1e-12:
                support = frozenset(i for i, t in zip(face, weights) if t > 1e-12)
                hits.append((support, fsum(t*data[i] for i, t in zip(face, weights))))
        if not hits or len({s for s, _ in hits}) != 1:
            raise ValueError("uncovered or ambiguous pupil sample")
        samples.append(hits[0][1])
    return dict(report, sample_opd_m=samples)
