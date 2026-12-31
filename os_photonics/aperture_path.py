"""Forward half-space propagation through finite grids in bench coordinates."""
import json
import sys
from math import fsum

from .finite_aperture import _number, _integrate, _pair


def _dot(x, y):
    return fsum(a*b for a, b in zip(x, y))


def _basis(frame):
    if not isinstance(frame, dict) or set(frame) != {"origin_nm", "u", "v"}:
        raise ValueError("supply first center origin_nm and u,v unit vectors")
    if any(not isinstance(a, list) or len(a) != 3 or not all(map(_number, a))
           for a in frame.values()):
        raise ValueError("expected finite xyz triples")
    u, v = frame["u"], frame["v"]
    if max(abs(_dot(u, u)-1), abs(_dot(v, v)-1), abs(_dot(u, v))) > 1e-12:
        raise ValueError("u,v must be orthonormal")
    return [u, v, [u[i-2]*v[i-1]-v[i-2]*u[i-1] for i in range(3)]]


def _screen(plane, step):
    keys = set(step) & {"mask", "jones"}
    if not keys:
        return plane
    vector = "ex" in plane
    if len(keys) > 1 or ("jones" in keys and not vector):
        raise ValueError("use one scalar mask or one Jones map on a vector field")
    names = ["ex", "ey"] if vector else ["field"]
    grid = plane[names[0]]
    screen = step[keys.pop()]

    def same_shape(array):
        return (isinstance(array, list) and len(array) == len(grid)
                and all(isinstance(row, list) and len(row) == len(grid[0]) for row in array))

    if (not isinstance(grid, list) or not grid or not isinstance(grid[0], list)
            or not same_shape(screen) or not all(same_shape(plane[k]) for k in names)):
        raise ValueError("screen must match the emitting grid")
    output = dict(plane)
    for name in names:
        output[name] = []
    for j, row in enumerate(screen):
        for name in names:
            output[name].append([])
        for i, entry in enumerate(row):
            incoming = [plane[name][j][i] for name in names]
            if not all(map(_pair, incoming)):
                raise ValueError("expected complex field pairs")
            if "mask" in step:
                if not _pair(entry):
                    raise ValueError("expected complex mask pairs")
                values = [complex(*entry)*complex(*a) for a in incoming]
            else:
                if (not isinstance(entry, list) or len(entry) != 2 or
                        any(not isinstance(r, list) or len(r) != 2 or
                            not all(map(_pair, r)) for r in entry)):
                    raise ValueError("expected complex 2x2 Jones matrices")
                values = [sum(complex(*a)*complex(*b) for a, b in zip(r, incoming))
                          for r in entry]
            for name, value in zip(names, values):
                output[name][-1].append([value.real, value.imag])
    return output


def _path(*, source, plane, frame, steps, capture=None, window=None, stop_before_last=False, emitters=None, intermediate=False, visibility=None):
    """Each intermediate grid becomes a new, truncated tangential boundary."""
    if not isinstance(steps, list) or not steps:
        raise ValueError("supply one or more observations")
    results = []
    for index, step in enumerate(steps):
        if stop_before_last and index == len(steps)-1:
            break
        keys = {"frame", "dx_nm", "dy_nm", "shape"}
        if not isinstance(step, dict) or not keys <= set(step) <= keys | {"subcells", "detector", "mask", "jones"}:
            raise ValueError("expected frame, pitches, shape and optional detector, screen and subcells")
        base, target = _basis(frame), _basis(step["frame"])
        shift = [a-b for a, b in zip(step["frame"]["origin_nm"], frame["origin_nm"])]
        anchor = [_dot(direction, shift) for direction in base]
        axes = [[_dot(direction, axis) for direction in base] for axis in target]
        emitter = _screen(plane, step)
        shape = step["shape"]
        first = (0,0)
        detector = step.get("detector")
        if window is not None and index == len(steps)-1:
            first,shape = window
            if any(first):
                detector = None
        result = _integrate(source=source, plane=emitter, origin_nm=[0, 0], target_origin_nm=[0, 0],
                            shape=shape, dx_nm=step["dx_nm"], dy_nm=step["dy_nm"],
                            gap_nm=anchor[2], subcells=step.get("subcells", 1), input_z_nm=0,
                            detector=detector, frame=(anchor, axes), first=first,
                            emitters=emitters, visibility=visibility, capture=capture if index == len(steps)-1 else None)
        if emitter is not plane:
            result["screened_input"] = emitter
        frame, plane = step["frame"], result["plane"]
        if intermediate or index+1 < len(steps):
            rows, cols = step["shape"]
            if min(anchor[2]+i*axes[0][2]*plane["dx_nm"]+j*axes[1][2]*plane["dy_nm"]
                   for i in (-.5, cols-.5) for j in (-.5, rows-.5)) <= 0:
                raise ValueError("intermediate stop crosses its source plane")
        result.update(frame=frame, normal=target[2])
        if stop_before_last:
            results.clear()
        results.append(result)
    return dict(status="propagated", source=source, steps=results)


def solve(*, source, plane, frame, steps):
    """Each intermediate grid becomes a new, truncated tangential boundary."""
    return _path(source=source, plane=plane, frame=frame, steps=steps)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
