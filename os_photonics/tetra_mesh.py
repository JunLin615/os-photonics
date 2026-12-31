"""Linear tetrahedra on right-handed Cartesian coordinates in nm."""

from itertools import permutations, product
from math import isfinite
import re


def _rows(x, n=None):
    if not isinstance(x, (list, tuple)) or not x or (n is not None and len(x) != n):
        raise ValueError("expected nonempty array of matching size")
    return x


def _label(s):
    if not isinstance(s, str) or not s.strip():
        raise ValueError("expected nonblank physical label")
    return s


def _number(x):
    if type(x) not in (int, float) or not isfinite(x):
        raise ValueError("expected finite coordinate or scale")
    return float(x)


def _indices(row, n, size):
    if any(type(i) is not int or not 0 <= i < size for i in _rows(row, n)):
        raise ValueError("expected zero-based vertex indices")
    return list(row)


def _orient(points, cells):
    """Normalize tetrahedra in place and index their singly incident faces."""
    if len(set(map(tuple, points))) != len(points):
        raise ValueError("duplicate vertex coordinates")
    used, faces = set(), {}
    for cell in cells:
        used.update(cell)
        origin = points[cell[0]]
        u, v, w = ([x-y for x, y in zip(points[i], origin)] for i in cell[1:])
        det = sum(u[i]*(v[j]*w[k]-v[k]*w[j]) for i, j, k in
                  ((0, 1, 2), (1, 2, 0), (2, 0, 1)))
        if not isfinite(det) or not det:
            raise ValueError("invalid tetrahedron volume")
        if det < 0:
            cell[2], cell[3] = cell[3], cell[2]
        a, b, c, d = cell
        for face in ((b,c,d), (a,d,c), (a,b,d), (a,c,b)):
            key = tuple(sorted(face))
            if key not in faces:
                faces[key] = face
                continue
            # A common face needs opposite cyclic order in its two cells.
            first = faces[key]
            if first is None or face in (first, first[1:]+first[:1], first[2:]+first[:2]):
                raise ValueError("nonmanifold face or overlapping neighbours")
            faces[key] = None
    if len(used) != len(points):
        raise ValueError("vertex unused by all tetrahedra")
    return {key: list(f) for key, f in faces.items() if f is not None}


def validate(mesh):
    """Copy a JSON mesh, checking incidence and orienting exterior faces outward."""
    if not isinstance(mesh, dict) or set(mesh) != {"vertices_nm", "tetrahedra",
                                                   "regions", "boundaries"}:
        raise ValueError("expected vertices_nm, tetrahedra, regions and boundaries")
    points = [list(map(_number, _rows(row, 3))) for row in _rows(mesh["vertices_nm"])]
    cells = [_indices(row, 4, len(points)) for row in _rows(mesh["tetrahedra"])]
    labels = list(map(_label, _rows(mesh["regions"], len(cells))))
    exterior = _orient(points, cells)
    if not isinstance(mesh["boundaries"], dict) or not mesh["boundaries"]:
        raise ValueError("expected exterior boundary groups")
    boundaries = {}
    for name, triangles in mesh["boundaries"].items():
        group = boundaries[_label(name)] = []
        for tri in _rows(triangles):
            key = tuple(sorted(_indices(tri, 3, len(points))))
            if key not in exterior:
                raise ValueError("duplicate or non-exterior boundary face")
            group.append(exterior.pop(key))
    if exterior:
        raise ValueError("missing boundary faces")
    return dict(vertices_nm=points, tetrahedra=cells, regions=labels, boundaries=boundaries)


def box(*, axes_nm, regions):
    """Six tetrahedra per brick, with region labels indexed by [x][y][z]."""
    axes = [list(map(_number, _rows(line))) for line in _rows(axes_nm, 3)]
    for line in axes:
        if len(line) < 2 or any(b <= a for a, b in zip(line, line[1:])):
            raise ValueError("expected strictly increasing axis with at least two nodes")
    nx, ny, nz = map(len, axes)
    points = list(map(list, product(*axes)))
    cells, labels = [], []
    for i, plane in enumerate(_rows(regions, nx-1)):
        for j, column in enumerate(_rows(plane, ny-1)):
            for k, label in enumerate(_rows(column, nz-1)):
                start = (i*ny+j)*nz+k
                for u, v, w in permutations((ny*nz, nz, 1)):
                    cells.append([start, start+u, start+u+v, start+u+v+w])
                    labels.append(_label(label))
    boundaries = {}
    for face in _orient(points, cells).values():
        for i, name in enumerate("xyz"):
            coords = {points[p][i] for p in face}
            if len(coords) == 1:
                suffix = "min" if coords == {axes[i][0]} else "max"
                boundaries.setdefault(name+suffix, []).append(face)
                break
    return dict(vertices_nm=points, tetrahedra=cells, regions=labels, boundaries=boundaries)


def _sections(text):
    if not isinstance(text, str):
        raise ValueError("supply ASCII MSH 2.2 text")
    lines = iter(line.strip() for line in text.splitlines() if line.strip())
    if [next(lines, "").split() for _ in range(3)] != [
            ["$MeshFormat"], ["2.2", "0", "8"], ["$EndMeshFormat"]]:
        raise ValueError("expected ASCII MSH 2.2, double precision")
    sections = {}
    for key in lines:
        if key not in ("$PhysicalNames", "$Nodes", "$Elements") or key in sections:
            raise ValueError("unsupported or repeated MSH section")
        size = int(next(lines, ""))
        rows = []
        for line in lines:
            if line == "$End"+key[1:]:
                break
            rows.append(line)
        else:
            raise ValueError("unterminated MSH section")
        _rows(rows, size)
        sections[key] = rows
    if not {"$Nodes", "$Elements"} <= sections.keys():
        raise ValueError("missing MSH nodes or elements")
    return sections


def load(*, text, scale_nm=1.):
    """Read linear ASCII Gmsh 2.2 with physically tagged triangles and tetrahedra."""
    scale = _number(scale_nm)
    if scale <= 0:
        raise ValueError("expected positive nm per input length unit")
    sections = _sections(text)
    names = {}
    for row in sections.get("$PhysicalNames", []):
        match = re.fullmatch(r'(\d+)\s+(\d+)\s+"([^"]+)"', row)
        if not match:
            raise ValueError("malformed physical name")
        key = int(match[1]), int(match[2])
        if key in names or key[1] < 1:
            raise ValueError("invalid or repeated physical tag")
        names[key] = _label(match[3])

    indices, points = {}, []
    for row in sections["$Nodes"]:
        tag, x, y, z = row.split()
        node = int(tag)
        if node < 1 or node in indices:
            raise ValueError("invalid or repeated node")
        indices[node] = len(points)
        points.append([float(c)*scale for c in (x,y,z)])

    elements, tags, boundaries = set(), {}, {}
    cells, labels = [], []
    for row in sections["$Elements"]:
        eid, kind, count, *data = map(int, row.split())
        if eid < 1 or eid in elements or kind not in (2, 4):
            raise ValueError("expected unique linear triangles and tetrahedra")
        elements.add(eid)
        dim = 2 if kind == 2 else 3
        if count < 1 or len(data) != count+dim+1 or data[0] < 1:
            raise ValueError("expected positive physical tag and matching connectivity")
        tag = data[0]
        name = names.get((dim, tag), str(tag))
        if tags.setdefault((dim, name), tag) != tag:
            raise ValueError("ambiguous physical name")
        if any(i not in indices for i in data[count:]):
            raise ValueError("unknown node")
        vertices = [indices[i] for i in data[count:]]
        if dim == 2:
            boundaries.setdefault(name, []).append(vertices)
        else:
            cells.append(vertices)
            labels.append(name)
    return validate(dict(vertices_nm=points, tetrahedra=cells,
                         regions=labels, boundaries=boundaries))


def refine(*, mesh):
    """Uniform red refinement. Return mesh and parent cell indices for field transfer."""
    from itertools import combinations
    mesh = validate(mesh)
    nodes = mesh["vertices_nm"]
    mids = {}

    def midpoint(a,b):
        key = tuple(sorted((a,b)))
        if key not in mids:
            mids[key] = len(nodes)
            nodes.append([(x+y)/2 for x,y in zip(nodes[a],nodes[b])])
        return mids[key]

    children = []
    for a,b,c,d in mesh["tetrahedra"]:
        ab,ac,ad,bc,bd,cd = [midpoint(i,j) for i,j in combinations((a,b,c,d),2)]
        children.extend([[a,ab,ac,ad],[b,ab,bc,bd],[c,ac,bc,cd],[d,ad,bd,cd]])
        # Split the central octahedron on its shortest diagonal.
        options = [(ab,cd,[ac,ad,bd,bc]),(ac,bd,[ab,ad,cd,bc]),(ad,bc,[ab,ac,cd,bd])]
        u,v,ring = min(options,key=lambda pair: sum((x-y)**2 for x,y in
                       zip(nodes[pair[0]],nodes[pair[1]])))
        children.extend([u,v,i,j] for i,j in zip(ring,ring[1:]+ring[:1]))
    boundaries = {}
    for name, faces in mesh["boundaries"].items():
        group = boundaries[name] = []
        for a,b,c in faces:
            x,y,z = midpoint(a,b),midpoint(b,c),midpoint(c,a)
            group.extend([[a,x,z],[b,y,x],[c,z,y],[x,y,z]])
    parents = [i//8 for i in range(len(children))]
    refined = validate(dict(vertices_nm=nodes,tetrahedra=children,boundaries=boundaries,
                            regions=[mesh["regions"][i] for i in parents]))
    return dict(mesh=refined,parent=parents)
