"""Ordered substitutions at the extremizing power vertices of a joint pupil fit."""
from fractions import Fraction as F
import json
import sys

from .sector_pupil import _number


def compare(*, result, source, kind, weights, component_W, survival):
    """Explain a residual interval against uniform survival and independent unit responses."""
    if not isinstance(source,str) or not source.strip() or kind not in ("synthetic","numerical","analytical"):
        raise ValueError("identify the independent numerical or synthetic reference")
    audit = result["spectrum"]
    n = len(audit["offsets_nm"])*2
    size = n+len(audit["bands"])-1
    if len(weights)!=size or len(component_W)!=size:
        raise ValueError("match reference weights and responses to all fitted components")
    w = list(map(_number,weights))
    reference = list(map(_number,component_W))
    f = _number(survival)
    core = sum(w[:n])
    if not 0<=f<=1 or min(w)<0 or not core or sum(w)!=1:
        raise ValueError("use fractions totaling one, a nonzero core and passive survival")

    def dot(a,b):
        return sum(x*y for x,y in zip(a,b))

    truth = f*dot(w,reference)
    rows = []
    if len(result["endpoints"])!=2 or len(result["residual_W"])!=2:
        raise ValueError("require both optical endpoints")
    for side,endpoint in enumerate(result["endpoints"]):
        index = endpoint["vertex"]
        point = list(map(F,audit["fit_vertices"][index]))
        bound = list(map(_number,endpoint["component_W"]))
        if len(point)!=size or min(point)<0 or sum(point)!=1 or len(bound)!=size:
            raise ValueError("invalid fitted powers or optical columns")
        final = _number(result["residual_W"][side])
        if final!=_number(result["vertex_residual_W"][index][side]):
            raise ValueError("endpoint does not match vertex")
        common = sum(point[:n])/core
        adjusted = [common*x for x in w[:n]]+point[n:]
        steps = dict(bands=f*dot(adjusted,reference),
                     core_shape=f*dot(point,reference),
                     core_response=f*dot(point,bound[:n]+reference[n:]),
                     outside_response=f*dot(point,bound),
                     fitted_mask=_number(endpoint["aligned_W"]),
                     registration=final)
        previous = truth
        increments = {}
        for key,value in steps.items():
            increments[key] = float(value-previous)
            previous = value
        rows.append(dict(vertex=index,steps_W={k:float(x) for k,x in steps.items()},
                         increments_W=increments))
    return dict(source=source,kind=kind,reference_W=float(truth),survival=survival,
                optical_status=result["status"],lower=rows[0],upper=rows[1])


if __name__=="__main__":
    print(json.dumps(compare(**json.load(sys.stdin)),allow_nan=False))
