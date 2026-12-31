"""Compare finite aperture quadrature and stop resampling at matched nodes."""
from copy import deepcopy
import json
import sys

from .aperture_path import solve as propagate


def _split(steps, index, factor):
    stop, outgoing = steps[index:index+2]
    frame = stop["frame"]
    x, y = stop["dx_nm"], stop["dy_nm"]
    shift = [(d/factor-d)/2 for d in (x, y)]
    frame["origin_nm"] = [o+shift[0]*u+shift[1]*v for o, u, v in
                          zip(frame["origin_nm"], frame["u"], frame["v"])]
    stop["dx_nm"], stop["dy_nm"] = x/factor, y/factor
    stop["shape"] = [n*factor for n in stop["shape"]]
    # Local detector coordinates are measured from the first cell center.
    if "detector" in stop:
        detector = stop["detector"]
        detector["center_nm"] = [v-d for v, d in zip(detector["center_nm"], shift)]
    for key in ("mask", "jones"):
        if key in outgoing:
            outgoing[key] = [[a for a in row for _ in range(factor)]
                             for row in outgoing[key] for _ in range(factor)]


def _difference(a, b):
    def changes(key):
        return max(abs(complex(*p)-complex(*q)) for row, other in
                   zip(a["plane"][key], b["plane"][key]) for p, q in zip(row, other))

    if "field" in a["plane"]:
        return dict(max_abs_field_change=changes("field"))
    result = dict(max_abs_ex_change_V_m=changes("ex"), max_abs_ey_change_V_m=changes("ey"))
    if "detector" in a:
        before, after = a["detector"], b["detector"]
        result.update(active_change_W=after["active_W"]-before["active_W"],
                      pixel_change_W=[[q-p for p, q in zip(r, s)]
                                      for r, s in zip(before["pixel_W"], after["pixel_W"])])
    return result


def solve(*, source, plane, frame, steps, stop_index, factor=2):
    """Split one finite stop while keeping the outgoing midpoint rule registered."""
    if (type(factor) is not int or factor < 2 or type(stop_index) is not int
            or not isinstance(steps, list) or not 0 <= stop_index < len(steps)-1):
        raise ValueError("expected an intermediate stop index and integer refinement >= 2")

    def run(path):
        return propagate(source=source, plane=plane, frame=frame, steps=path)["steps"][-1]

    original = run(steps)
    # Copy each step separately so shared frames cannot move together.
    dense = [deepcopy(step) for step in steps]
    outgoing = dense[stop_index+1]
    outgoing["subcells"] = factor*outgoing.get("subcells", 1)
    quadrature = run(dense)
    split = [deepcopy(step) for step in steps]
    _split(split, stop_index, factor)
    sampled = run(split)
    result = dict(source=source, status="compared", stop_index=stop_index, factor=factor,
                  original=original, dense_quadrature=quadrature, split_stop=sampled,
                  split_geometry=split[stop_index], quadrature_change=_difference(original, quadrature),
                  resampling_change=_difference(quadrature, sampled))
    json.dumps(result, allow_nan=False)
    return result


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
