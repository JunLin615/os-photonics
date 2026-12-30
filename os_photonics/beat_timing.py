"""Clock and phase regions for calibrated coherent two-line exposures."""
from math import ceil, floor, isfinite, pi, tau
import json
import sys
from .beat_calibration import infer as calibrate, _interval


def _clip(poly,slope,intercept,sign):
    def value(v):
        return sign*(v[1]+slope*v[0]-intercept)
    result = []
    for p,q in zip(poly,poly[1:]+poly[:1]):
        a,b = value(p),value(q)
        if a>=0:
            result.append(p)
        if a<0<b or b<0<a:
            t = a/(a-b)
            result.append(tuple(x+t*(y-x) for x,y in zip(p,q)))
    return result


def _intersect(polygons,slope,arcs):
    result = []
    for poly in polygons:
        values = [p+slope*t for t,p in poly]
        for a,b in arcs:
            slack = 1e-12*(1+max(map(abs,values)))
            start = ceil((min(values)-b-slack)/tau)
            end = floor((max(values)-a+slack)/tau)
            if end-start>256:
                raise ValueError("reduce clock range or beat separation")
            for k in range(start,end+1):
                entry = _clip(poly,slope,a+k*tau-slack,1)
                entry = _clip(entry,slope,b+k*tau+slack,-1)
                if entry:
                    result.append(entry)
                    if len(result)>512:
                        raise ValueError("too many timing aliases")
    return result


def _describe(poly):
    t,p = zip(*poly)
    return dict(offset_s=[min(t),max(t)],phase_rad=[min(p),max(p)],vertices_s_rad=poly)


def infer(*,source,clock,offset_s,fit,holdout=(),phase_rad=(-pi,pi)):
    """A positive offset opens the physical shutter later than indicated."""
    if (not all(isinstance(s,str) and s.strip() for s in (source,clock))
            or not 1<=len(fit)<=6 or len(holdout)>4):
        raise ValueError("use a shared phase clock, one to six fits and up to four checks")
    l,h = _interval(offset_s)
    a,b = _interval(phase_rad)
    if a < -pi or b > pi:
        raise ValueError("use a principal phase prior")
    polygons = [[(l,a),(h,a),(h,b),(l,b)]]
    ids = set()
    def evaluate(row):
        name = row["id"]
        if (not isinstance(name,str) or not name.strip() or name in ids
                or row.get("clock")!=clock):
            raise ValueError("distinct pair ids and a common clock required")
        ids.add(name)
        x,y = row["wavelengths_nm"]
        if not (0<x and 0<y and x!=y and isfinite(x+y)):
            raise ValueError("two distinct ordered positive wavelengths required")
        slope = tau*299792458e9*((y-x)/x)/y
        if not isfinite(slope) or max(abs(l*slope),abs(h*slope))>1e6:
            raise ValueError("unresolved beat phase")
        # Every acquisition set has its own unknown gain and offset.
        check = calibrate(source=source,clock=clock,gain=row["gain"],offset_J=row["offset_J"],
                          fit=row["gates"])
        return slope,check
    pairs = []
    for row in fit:
        slope,result = evaluate(row)
        if result["status"]!="fit_compatible":
            return dict(status=result["status"],id=row["id"])
        arcs = result["phase_rad"]
        pairs.append(dict(id=row["id"],phase_rad=arcs,slope_rad_s=slope))
        polygons = _intersect(polygons,slope,arcs)
        if not polygons:
            return dict(status="inconsistent",pairs=pairs)
    checks = []
    joint = polygons
    for row in holdout:
        slope,result = evaluate(row)
        if result["status"]=="unresolved":
            checks.append(dict(id=row["id"],status="unresolved"))
            continue
        arcs = result.get("phase_rad",[])
        kept = [i for i,v in enumerate(polygons) if _intersect([v],slope,arcs)]
        checks.append(dict(id=row["id"],phase_rad=arcs,compatible_regions=kept))
        joint = _intersect(joint,slope,arcs)
    return dict(status="fit_compatible",source=source,clock=clock,pairs=pairs,
                regions=list(map(_describe,polygons)),holdout=checks,
                joint_compatible=bool(joint) if holdout and all("phase_rad" in v for v in checks) else None)


if __name__=="__main__":
    print(json.dumps(infer(**json.load(sys.stdin)),allow_nan=False))
