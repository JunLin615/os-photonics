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
