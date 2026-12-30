"""Compare linear optical path fields over intersecting planar triangles."""
from fractions import Fraction
from math import fsum, hypot, sqrt

from .triangle_pupil import _field, _finite, _metrics
from .pupil_coherence import _coherent


def _orient(a, b, c):
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])


def _hull(points):
    def chain(vertices):
        result = []
        for p in vertices:
            while len(result) > 1 and _orient(result[-2], result[-1], p) <= 0:
                result.pop()
            result.append(p)
        return result[:-1]
    ordered = sorted(points)
    return chain(ordered)+chain(reversed(ordered))


def _intersection(a, b):
    # Both triangles are counterclockwise. Endpoints on the other
    # boundary (including collinear segments) are handled by containment.
    points = set()
    for subject, other in ((a, b), (b, a)):
        for p in subject:
            if all(_orient(other[i-1], other[i], p) >= 0 for i in range(3)):
                points.add(p)
    for i, q in enumerate(a):
        p = a[i-1]
        for j, s in enumerate(b):
            r = b[j-1]
            u, v = _orient(r, s, p), _orient(r, s, q)
            if u*v < 0 and _orient(p, q, r)*_orient(p, q, s) < 0:
                t = u/(u-v)
                points.add(tuple(x+t*(y-x) for x, y in zip(p, q)))
    return _hull(points)


def _pairs(left, right):
    for i, (a, box, _) in enumerate(left):
        for j, (b, other, _) in enumerate(right):
            if left is right and i >= j:
                continue
            if any(x1 <= y0 or y1 <= x0 for (x0, x1), (y0, y1) in zip(box, other)):
                continue
            poly = _intersection(a, b)
            if len(poly) >= 3:
                yield i, j, poly


def _mesh(request, name):
    faces, data = _field(**request)
    return _geometry(faces, {i: Fraction(v) for i, v in data.items()}, name)


def _geometry(faces, data, name):
    mesh = []
    for ids, xyz, _ in faces:
        xy = [(Fraction(x), Fraction(y)) for x, y, _ in xyz]
        values = [data[i] for i in ids]
        if _orient(*xy) < 0:
            xy.reverse()
            values.reverse()
        box = [(min(c), max(c)) for c in zip(*xyz)][:2]
        mesh.append((xy, box, values))
    for i, j, _ in _pairs(mesh, mesh):
        raise ValueError(f"positive-area overlap within {name} at triangles {i}, {j}")
    return mesh, faces[0][1][0][2]


def _path(face, p):
    (a, b, c), _, (u, v, w) = face
    return u+((v-u)*_orient(a, p, c)+(w-u)*_orient(a, b, p))/_orient(a, b, c)


def _coverage(mesh, covered):
    areas = [_orient(*xy)/2 for xy, _, _ in mesh]
    missing = [a-b for a, b in zip(areas, covered)]
    if min(missing) < 0:
        raise ValueError("excess pupil coverage")
    return dict(area_m2=fsum(map(float, areas)), uncovered_m2=fsum(map(float, missing)),
                uncovered_faces=[i for i, m in enumerate(missing) if m],
                uncovered_by_face_m2=list(map(float, missing)))


def _intensity(mesh, values):
    if (not isinstance(values, (list, tuple)) or len(values) != len(mesh)
            or not all(_finite(v) and v >= 0 for v in values)):
        raise ValueError("expected finite nonnegative irradiance per triangle on both pupils")
    flux = list(map(Fraction, values))
    total = sum(v*_orient(*xy)/2 for v, (xy, _, _) in zip(flux, mesh))
    if not total or not float(total):
        raise ValueError("each mode needs positive power")
    return flux, total


def pupil_difference(a, b, *, wavelength_nm=None, irradiance_a_W_m2=None, irradiance_b_W_m2=None):
    """Integrate a minus b on the common pupil only. See docs/film_probe.md."""
    if wavelength_nm is not None and (not _finite(wavelength_nm) or wavelength_nm <= 0):
        raise ValueError("expected positive vacuum wavelength in nm")
    left, za = _mesh(a, "a")
    right, zb = _mesh(b, "b")
    if za != zb:
        raise ValueError("expected coplanar registered pupils")
    weights = None
    if irradiance_a_W_m2 is not None or irradiance_b_W_m2 is not None:
        if wavelength_nm is None:
            raise ValueError("weighted reception needs a vacuum wavelength")
        ia, pa = _intensity(left, irradiance_a_W_m2)
        ib, pb = _intensity(right, irradiance_b_W_m2)
        weights, mismatch = [], []
    ca, cb = [0]*len(left), [0]*len(right)
    nodes, faces, values, areas = [], [], [], []
    for i, j, polygon in _pairs(left, right):
        start = len(nodes)
        if not nodes:
            origin = polygon[0]
        for p in polygon:
            nodes.append([float(x-o) for x, o in zip(p, origin)])
            values.append(_path(left[i], p)-_path(right[j], p))
        for k in range(2, len(polygon)):
            area = _orient(polygon[0], polygon[k-1], polygon[k])/2
            if float(area) <= 0:
                raise ValueError("unresolved overlap area")
            ca[i] += area
            cb[j] += area
            faces.append((start, start+k-1, start+k))
            areas.append(float(area))
            if weights is not None:
                # Each term is the geometric mean of the powers on the
                # common triangle after normalizing over both full modes.
                u, v = area*ia[i]/pa, area*ib[j]/pb
                x, y = sqrt(float(u)), sqrt(float(v))
                w = x*y
                if x+y:
                    mismatch.append((float(u-v)/(x+y))**2)
                if ia[i] and ib[j] and not w:
                    raise ValueError("unresolved coherent overlap weight")
                weights.append(w)
    report = dict(a=_coverage(left, ca), b=_coverage(right, cb), common_m2=fsum(areas))
    if weights is not None:
        for key, flux, total, covered in (("a", ia, pa, ca), ("b", ib, pb, cb)):
            common = sum(v*area for v, area in zip(flux, covered))
            report[key].update(power_W=float(total), uncovered_W=float(total-common))
            mismatch.append(float((total-common)/total))
    if wavelength_nm is not None:
        report["coherent"] = None
    if not faces:
        return dict(report, status="disjoint", difference=None)
    partial = any(report[key]["uncovered_faces"] for key in ("a", "b"))
    if wavelength_nm is not None:
        twice_a = sum(_orient(*xy) for xy, _, _ in left)
        twice_b = sum(_orient(*xy) for xy, _, _ in right)
        factor = (2*sum(ca))**2/(twice_a*twice_b)
        loss = float(1-factor)
        if weights is not None:
            # Half the squared L2 distance of normalized real amplitudes
            # is one minus their overlap. Keep small deficits directly.
            deficit = .5*fsum(mismatch)
            loss = deficit*(2-deficit)
        report["coherent"] = _coherent(values, faces, areas, wavelength_nm,
                                         float(factor), loss, weights)
    result = _metrics(nodes, faces, list(map(float, values)), areas)
    result["rms_m"] = hypot(result["piston_m"], result["piston_removed_rms_m"])
    return dict(report, status="partial" if partial else "full", difference=result)
