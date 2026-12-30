"""Redistribute planar layers without changing point-load or probe indices."""
from .film_loads import _vector


def redistribute_depth(*, nodes_m, tetrahedra, depths_m):
    """Return nodes with the original z levels mapped to prescribed depths.

    The front and rear planes must stay fixed. Each tetrahedron must span
    exactly one layer. The map is affine with positive Jacobian on every
    layer, preserving conformity and orientation of a valid input mesh.
    """
    if not nodes_m or not tetrahedra or not all(_vector(p, 3) for p in nodes_m):
        raise ValueError("supply finite 3D mesh coordinates and cells")
    levels = sorted(set(p[2] for p in nodes_m))
    if (len(levels) < 2 or not _vector(depths_m, len(levels))
            or depths_m[0] != levels[0] or depths_m[-1] != levels[-1]
            or any(a >= b for a, b in zip(depths_m, depths_m[1:]))):
        raise ValueError("need increasing depths preserving both boundaries")
    index = {v: i for i, v in enumerate(levels)}
    layers = [index[p[2]] for p in nodes_m]
    for cell in tetrahedra:
        if (len(cell) != 4 or any(type(i) is not int or not 0 <= i < len(layers) for i in cell)
                or len(set(cell)) != 4):
            raise ValueError("invalid tetrahedral indices")
        ids = [layers[i] for i in cell]
        if max(ids)-min(ids) != 1:
            raise ValueError("each tetrahedron must span two adjacent levels")
    return [[x, y, depths_m[i]] for (x, y, _), i in zip(nodes_m, layers)]
