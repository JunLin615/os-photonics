"""Synthetic asymmetric partition, sparse Gmsh tags and topology failures."""
from collections import Counter
from copy import deepcopy
import json
from os_photonics.tetra_mesh import load, validate, box


def reject(func, *args, **kwargs):
    try:
        func(*args, **kwargs)
    except ValueError:
        return
    raise AssertionError("invalid input accepted")


def subtract(a, b):
    return [x-y for x, y in zip(a, b)]


def cross(u, v):
    a, b, c = u
    x, y, z = v
    return [b*z-c*y, c*x-a*z, a*y-b*x]


axes = [[-3, 0, 2], [1, 3, 6], [0, 2, 8]]
regions = [[["a", "b"], ["a", "a"]], [["c", "c"], ["c", "b"]]]
mesh = box(axes_nm=axes, regions=regions)
assert validate(json.loads(json.dumps(mesh))) == mesh
assert len(mesh["tetrahedra"]) == 48 and len(mesh["vertices_nm"]) == 27
p = mesh["vertices_nm"]
volumes = Counter()
for label, cell in zip(mesh["regions"], mesh["tetrahedra"]):
    a, b, c, d = map(p.__getitem__, cell)
    n = cross(subtract(b, a), subtract(c, a))
    det = sum(x*y for x, y in zip(n, subtract(d, a)))
    assert det > 0
    volumes[label] += det/6
assert volumes == dict(a=84, b=72, c=44)
for axis, area in enumerate([40,40,25]):
    for side, sign in (("min", -1), ("max", 1)):
        triangles = mesh["boundaries"]["xyz"[axis]+side]
        assert len(triangles) == 8
        total = 0
        for triangle in triangles:
            a, b, c = map(p.__getitem__, triangle)
            projected = sign*cross(subtract(b,a), subtract(c,a))[axis]/2
            assert projected > 0
            total += projected
        assert total == area
print("Synthetic nm^3", volumes)

msh = """$MeshFormat
2.2 0 8
$EndMeshFormat
$PhysicalNames
2
2 7 "port A"
3 7 "core"
$EndPhysicalNames
$Nodes
4
10 0 0 0
42 1 0 0
9 0 1 0
8 0 0 1
$EndNodes
$Elements
5
8 2 2 7 5 10 42 9
1 2 2 8 6 10 42 8
2 2 2 8 7 10 9 8
3 2 2 8 8 42 9 8
7 4 2 7 2 10 42 8 9
$EndElements
"""
single = load(text=msh, scale_nm=1000)
assert single["vertices_nm"][1] == [1000,0,0]
assert single["tetrahedra"] == [[0,1,2,3]] and single["regions"] == ["core"]
assert single["boundaries"]["port A"] == [[0,2,1]]
assert len(single["boundaries"]["8"]) == 3
for old, new in (("2.2 0", "2.2 1"), ("42 1", "10 1"), ("0 0 1", "1 1 0"),
                 ("10 9 8", "10 42 8"), ("42 9 8", "42 9 80"), ("7 4 2", "7 11 2"),
                 ("2 7 2", "2 0 2"), ("5\n8 2", "6\n8 2"), ("port A", "8")):
    reject(load, text=msh.replace(old, new))
reject(load, text=msh, scale_nm=0)
reject(box, axes_nm=axes, regions=regions[:1])
reject(box, axes_nm=[[0,1,1], *axes[1:]], regions=regions)
for key, row in (("vertices_nm", [0,1,float("nan")]), ("tetrahedra", [True,2,3,4]),
                 ("tetrahedra", mesh["tetrahedra"][1]), ("regions", " ")):
    other = deepcopy(mesh)
    other[key][0] = row
    reject(validate, other)
other = deepcopy(mesh)
other["boundaries"]["xmin"].pop()
reject(validate, other)
