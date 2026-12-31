"""Project integrated thermal powers and sample temperatures on a bench grid."""
from itertools import permutations, product
from math import fsum, prod

import numpy as np

from .guide_overlap import intersect
from .space_guide import _real


def project(*, boxes, target, temperature_K=None):
    """Uniform sources on independent oriented boxes, piecewise constant target states."""
    if target["frame"] != "bench":
        raise ValueError("require a common bench frame")
    origin = _real(target["origin_m"], (3,))
    pitch = _real(target["spacing_m"], (3,))
    shape = target["shape"]
    if (len(shape) != 3 or any(type(n) is not int or n <= 0 for n in shape)
            or min(pitch) <= 0 or not boxes):
        raise ValueError("require positive dimensions and nonempty boxes")
    count = prod(shape)
    temperatures = None if temperature_K is None else _real(temperature_K, (count,))
    if temperatures is not None and min(temperatures) < 0:
        raise ValueError("negative absolute temperature")
    powers = np.zeros(count)
    rows = []
    # Six disjoint tetrahedra about the body diagonal of a target cell.
    tetra = [np.vstack((np.zeros(3), np.cumsum(np.eye(3)[list(p)], axis=0))) * pitch
             for p in permutations(range(3))]
    for box in boxes:
        axes = _real(box["axes"], (3,3))
        size = _real(box["size_m"], (3,))
        center = _real(box["center_m"], (3,)) - origin
        watts = float(_real(box["power_W"], ()))
        if (watts < 0 or min(size) <= 0 or np.linalg.norm(axes.T@axes-np.eye(3)) > 1e-10
                or np.linalg.det(axes) < 0):
            raise ValueError("need positive sizes, proper rotation and nonnegative W")
        radius = abs(axes) @ (size/2)
        lo, hi = (center-radius)/pitch, (center+radius)/pitch
        complete = bool((lo >= 0).all() and (hi <= shape).all())
        start = np.floor(np.clip(lo, 0, shape)).astype(int)
        stop = np.ceil(np.clip(hi, 0, shape)).astype(int)
        weights = []
        for x,y,z in product(*(range(a,b) for a,b in zip(start, stop))):
            delta = pitch*[x,y,z]-center
            volumes = []
            for vertices in tetra:
                result = intersect((vertices+delta)@axes, np.zeros((4,3)), size, axes,
                                   mean_motion=True)
                if result is not None:
                    volumes.append(result[0])
            if volumes:
                j = x+shape[0]*(y+shape[1]*z)
                w = fsum(volumes)/float(size.prod())
                powers[j] += watts*w
                weights.append([j,w])
        fraction = fsum(w for j,w in weights)
        mean = None
        if temperatures is not None and fraction > 0:
            mean = fsum(w*temperatures[j] for j,w in weights)/fraction
        rows.append(dict(segment=box["segment"], weights=weights, covered_fraction=fraction,
                         full_extent=complete, input_W=watts, covered_mean_K=mean,
                         mean_K=mean if complete else None))
    total = fsum(row["input_W"] for row in rows)
    full = all(r["full_extent"] for r in rows)
    grid = dict(target, generation_W_m3=(powers/float(pitch.prod())).tolist()) if full else None
    return dict(grid=grid, target=target, rows=rows, covered_heat_W=powers.tolist(), input_W=total,
                remainder_W=total-fsum(powers), full_extent=full)


def _cut(vertices, normal, limit):
    """Split a convex polyhedron in unit cell coordinates, inside first."""
    from scipy.spatial import ConvexHull
    d = vertices@normal-limit
    if d.max() <= 0:
        return vertices, None
    if d.min() >= 0:
        return None, vertices
    triangles = ConvexHull(vertices).simplices
    # Both orientations include each edge, plus harmless face diagonals.
    edges = np.vstack([triangles[:,[a,b]] for a,b in ((0,1),(1,2),(2,0))])
    i,j = np.unique(np.sort(edges,axis=1),axis=0).T
    cross = d[i]*d[j] < 0
    i,j = i[cross],j[cross]
    points = vertices[i]+(vertices[j]-vertices[i])*(d[i]/(d[i]-d[j]))[:,None]

    def hull(keep):
        v = np.vstack((vertices[keep],points))
        if len(v) < 4 or np.linalg.matrix_rank(v-v[0],tol=1e-12) < 3:
            return None
        return v[ConvexHull(v).vertices]

    return hull(d<=0), hull(d>=0)


def partition(*, boxes, materials, target, temperature_K=None):
    """First box owns each occupied volume. Preserve heat density on surviving parts."""
    from scipy.spatial import ConvexHull
    if (len(materials) != len(boxes) or
            not all(isinstance(m,str) and m.strip() for m in materials)):
        raise ValueError("provide one material name per box")
    raw = project(boxes=boxes, target=target, temperature_K=temperature_K)
    origin = np.asarray(target["origin_m"])
    pitch = np.asarray(target["spacing_m"])
    cell_volume = float(pitch.prod())
    count = prod(target["shape"])
    heat = np.zeros(count)
    fractions = {m:np.zeros(count) for m in materials}
    candidates = {}
    owned = [[] for _ in boxes]
    for index,row in enumerate(raw["rows"]):
        for cell,w in row["weights"]:
            candidates.setdefault(cell,[]).append((index,w))
    cube = np.array(list(product((0.,1.),repeat=3)))
    for cell,indices in candidates.items():
        corner = origin+pitch*np.unravel_index(cell,target["shape"],order="F")
        free = [cube]
        for index,w in indices:
            box = boxes[index]
            size = np.asarray(box["size_m"])
            volume = float(size.prod())
            if len(indices) == 1:
                fraction = w*volume/cell_volume
            else:
                delta = np.asarray(box["center_m"])-corner
                axes = np.asarray(box["axes"]).T
                remainder = []
                fraction = 0.
                # Keep the first violated face of each piece, so the outside
                # pieces remain disjoint even across three or more boxes.
                for piece in free:
                    for normal,half in zip(np.vstack((axes,-axes)), np.tile(size/2,2)):
                        piece, outside = _cut(piece,normal*pitch,half+normal@delta)
                        if outside is not None:
                            remainder.append(outside)
                        if piece is None:
                            break
                    if piece is not None:
                        fraction += ConvexHull(piece).volume
                free = remainder
            if fraction > 0:
                weight = fraction*cell_volume/volume
                owned[index].append([cell,weight])
                fractions[materials[index]][cell] += fraction
                heat[cell] += weight*box["power_W"]
    rows = []
    for m,row,weights in zip(materials,raw["rows"],owned):
        f = fsum(w for _,w in weights)
        watts = row["input_W"]
        mean = None
        if temperature_K is not None and f > 0:
            mean = fsum(w*temperature_K[cell] for cell,w in weights)/f
        rows.append(dict(segment=row["segment"],material=m,weights=weights,
                         owned_fraction=f,owned_W=f*watts,covered_mean_K=mean,
                         displaced_W=(row["covered_fraction"]-f)*watts))
    grid = dict(target,generation_W_m3=(heat/cell_volume).tolist()) if raw["full_extent"] else None
    return dict(rows=rows,material_fraction={m:v.tolist() for m,v in fractions.items()},
                free_fraction=(1-sum(fractions.values())).tolist(), grid=grid,
                input_W=raw["input_W"], outside_W=raw["remainder_W"],
                displaced_W=fsum(r["displaced_W"] for r in rows), owned_W=fsum(heat),
                covered_heat_W=heat.tolist())
