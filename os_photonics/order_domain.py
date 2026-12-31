"""Affine multi-parameter manufacturing limits and sampled receiver challenges."""
from fractions import Fraction
import json
import sys

from .order_process import _fabricate, solve as screen
from .rcwa import _real


def _q(v):
    return Fraction(str(_real(v,False)))


def _features(solver,geometry,changes):
    """Evaluate thickness and grid intervals without differencing rounded totals."""
    for i,(layer,delta) in enumerate(zip(geometry["layers"],changes)):
        yield (i,"depth",0), _q(layer["thickness_nm"])+_q(delta.get("depth_nm",0))
        if solver=="rcwa":
            axes = [("x","edges_nm",[_q(w) for w,_ in layer["segments"]])]
        else:
            axes = []
            for axis,n in (("x",len(layer["indices"][0])),("y",len(layer["indices"]))):
                period = geometry["period_nm"] if axis=="x" else geometry.get("period_y_nm",geometry["period_nm"])
                widths = layer.get("widths_"+axis+"_nm")
                axes.append((axis,"edges_"+axis+"_nm",
                             list(map(_q,widths)) if widths else [_q(period)/n]*n))
        for axis,key,widths in axes:
            edges = [0]+list(map(_q,delta.get(key,[0]*(len(widths)-1))))+[0]
            for j,w in enumerate(widths):
                yield (i,axis,j), w+edges[j+1]-edges[j]


def _limits(solver,geometry,modes,width,depth):
    zero = [{} for _ in geometry["layers"]]
    nominal = dict(_features(solver,geometry,zero))
    displaced = {}
    for name,changes in modes.items():
        _fabricate(solver,geometry,changes,width,depth)
        displaced[name] = dict(_features(solver,geometry,changes))
    rows = []
    allowed = Fraction(1)
    for key,v in nominal.items():
        i,axis,j = key
        minimum = _q(depth if axis=="depth" else width)
        slope = {name:sample[key]-v for name,sample in displaced.items()}
        radius = sum(map(abs,slope.values()))
        if v<minimum:
            allowed = None
        elif radius and allowed is not None:
            allowed = min(allowed,(v-minimum)/radius)
        rows.append(dict(layer=i,axis=axis,index=j,range_nm=[float(v-radius),float(v+radius)],
                         required_nm=float(minimum),passes=v-radius>=minimum,
                         minimum_at={k:(a<0)-(a>0) for k,a in slope.items()}))
    return dict(features=rows, feasible=allowed==1,
                max_scale=float(allowed) if allowed is not None else None,
                exact_scale=str(allowed) if allowed is not None else None)


def _point(modes,coords):
    if set(coords)!=set(modes) or any(abs(_q(v))>1 for v in coords.values()):
        raise ValueError("one coordinate in [-1,1] per process mode")
    result = []
    for changes in zip(*modes.values()):
        row = {}
        for name,change in zip(modes,changes):
            for key,value in change.items():
                if key.startswith("edges"):
                    offsets = row.setdefault(key,[0]*len(value))
                    for j,d in enumerate(value):
                        offsets[j] += _q(coords[name])*_q(d)
                else:
                    row[key] = row.get(key,0)+_q(coords[name])*_q(value)
        result.append({k:list(map(float,v)) if isinstance(v,list) else float(v) for k,v in row.items()})
    return result


def solve(*,model,designs,modes,min_width_nm,min_depth_nm,points,requirements,holdouts=None):
    """Independent normalized errors, each sharing its signed perturbation across layers."""
    if not modes or not designs or not points or model["solver"] not in ("rcwa","crossed"):
        raise ValueError("require process modes, designs, points and known solver")
    limits = {k:_limits(model["solver"],g,modes,_real(min_width_nm),_real(min_depth_nm))
              for k,g in designs.items()}
    scenarios = {k:_point(modes,p) for k,p in points.items()}
    sampled = screen(model=model,designs=designs,scenarios=scenarios,min_width_nm=min_width_nm,
                     min_depth_nm=min_depth_nm,requirements=requirements,holdouts=holdouts)
    if sampled.get("status")=="missing_dependency":
        return dict(sampled,limits=limits)
    candidates = [k for k in sampled["shortlist"] if limits[k]["feasible"]]
    return dict(status="sampled" if candidates else "none_pass",limits=limits,
                candidates=candidates,modes=modes,points=points,sampled=sampled)


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
