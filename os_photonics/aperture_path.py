"""Forward half-space propagation through finite grids in bench coordinates."""
import json
import sys
from math import fsum

from .finite_aperture import _number, _integrate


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


def solve(*, source, plane, frame, steps):
    """Each intermediate grid becomes a new, truncated tangential boundary."""
    if not isinstance(steps, list) or not steps:
        raise ValueError("supply one or more observations")
    results = []
    for index, step in enumerate(steps):
        keys = {"frame", "dx_nm", "dy_nm", "shape"}
        if not isinstance(step, dict) or not keys <= set(step) <= keys | {"subcells", "detector"}:
            raise ValueError("expected frame, pitches, shape and optional detector and subcells")
        base, target = _basis(frame), _basis(step["frame"])
        shift = [a-b for a, b in zip(step["frame"]["origin_nm"], frame["origin_nm"])]
        anchor = [_dot(direction, shift) for direction in base]
        axes = [[_dot(direction, axis) for direction in base] for axis in target]
        result = _integrate(source=source, plane=plane, origin_nm=[0, 0], target_origin_nm=[0, 0],
                            shape=step["shape"], dx_nm=step["dx_nm"], dy_nm=step["dy_nm"],
                            gap_nm=anchor[2], subcells=step.get("subcells", 1), input_z_nm=0,
                            detector=step.get("detector"), frame=(anchor, axes))
        frame, plane = step["frame"], result["plane"]
        if index+1 < len(steps):
            rows, cols = step["shape"]
            if min(anchor[2]+i*axes[0][2]*plane["dx_nm"]+j*axes[1][2]*plane["dy_nm"]
                   for i in (-.5, cols-.5) for j in (-.5, rows-.5)) <= 0:
                raise ValueError("intermediate stop crosses its source plane")
        result.update(frame=frame, normal=target[2])
        results.append(result)
    return dict(status="propagated", source=source, steps=results)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
