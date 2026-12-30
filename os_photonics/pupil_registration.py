"""Resolve two periodic pupil shutters against a common pilot translation."""
from fractions import Fraction as F
import json
import sys
from .count_limits import solve as count_limits
from .pupil_budget import _span
from .pupil_counts import _ratio
from .pupil_stokes import _clip
from .sector_pupil import _interval,_number


def _keep(period,blocked,probe,offset):
    # Integrate the periodic indicator by an exact antiderivative.
    def closed(x):
        n,t = divmod(x-offset,period)
        return n*blocked+min(t,blocked)
    a,b = probe
    return 1-(closed(b)-closed(a))/(b-a)


def _pieces(period,blocked,origin,probes,shift):
    # Only crossings of a probe edge by a stop edge change the slope.
    l,h = shift
    knots = {l,h}
    for probe in probes:
        for x in probe:
            for edge in (origin,origin+blocked):
                start = x-edge
                j = (l-start)//period+1
                while start+j*period<h:
                    knots.add(start+j*period)
                    j += 1
    points = sorted(knots)
    return list(zip(points,points[1:])) or [(l,l)]


def _fit(period,blocked,origin,rows,shift,unit):
    g,h = unit
    if g>h:
        return []
    cells = []
    for a,b in _pieces(period,blocked,origin,[r[0] for r in rows],shift):
        # Coordinates are shift and reciprocal gain. An ideal survival
        # y can match the net ratio interval [l,r] if
        # l/gain-error <= y <= r/gain+error. Also require l<=gain.
        poly = [(a,1/h),(b,1/h),(b,1/g),(a,1/g)]
        for probe,l,r,error in rows:
            left = _keep(period,blocked,probe,a+origin)
            right = _keep(period,blocked,probe,b+origin)
            m = (right-left)/(b-a) if a!=b else F(0)
            c = left-m*a
            poly = _clip(_clip(poly,-m,l,c+error),m,-r,error-c)
            if not poly:
                break
        if poly:
            vertices = list(dict.fromkeys(poly))
            cells.append(dict(shift_u=_span([s for s,z in vertices]),
                              vertices=[[str(s),str(z)] for s,z in vertices]))
    return cells


def _fiducial(*,source,kind,frames,alpha,width_u,zero_u,unit_ratio,shift,
              same_translation,linear_poisson,simultaneous,shared_ratio,unsaturated):
    if not all(x is True for x in (same_translation,simultaneous,shared_ratio,unsaturated)):
        return dict(status="unresolved",reason="confirm common translation and reference"),None
    width = _number(width_u)
    a,b = _interval(zero_u)
    if width<=0 or shift[0]+a < -width/2 or shift[1]+b > width/2:
        raise ValueError("stay within the calibrated linear edge range")
    g,h = _interval(unit_ratio)
    if g<=0 or len(frames)!=2 or {r["pattern"] for r in frames}!={"clear","edge"}:
        raise ValueError("use one clear and one edge frame with a positive gain")
    raw = []
    for frame in frames:
        row = dict(frame)
        del row["pattern"]
        if "unit_ratio" in row or "stable_background" not in row:
            raise ValueError("give separate dark pairs and one shared fiducial gain")
        raw.append(dict(row,unit_ratio=unit_ratio))
    audit = count_limits(source=source,kind=kind,frames=raw,alpha=alpha,
                         linear_poisson=linear_poisson)
    report = dict(counts=audit,status="incompatible")
    if audit["status"]!="bounded":
        return report,None
    products = {frame["pattern"]:tuple(map(_number,_ratio(row,float(h))))
                for frame,row in zip(frames,audit["rows"])}
    c,d = products["clear"]
    e,f = products["edge"]
    g,h = max(c,e,g),min(d,h)
    if g>h or e>f:
        return report,None
    # The clear and edge gains are common. Their joint rectangle
    # projects to one survival interval. Invert the calibrated ramp
    # and subtract the unknown zero before intersecting pilot shifts.
    low,high = e/h,min(F(1),f/g)
    x,y = (low-F(1,2))*width-b,(high-F(1,2))*width-a
    report.update(edge_fraction=_span([low,high]),inferred_shift_u=_span([x,y]))
    l,r = max(x,shift[0]),min(y,shift[1])
    if l>r:
        return report,None
    report.update(status="not_excluded",shift_u=_span([l,r]),shift_exact=list(map(str,(l,r))))
    return report,(l,r)


def solve(*,source,kind,frames,alpha,period_u,blocked_u,shift_u,unit_ratio,
          weight_error,chromatic_error,linear_poisson,simultaneous,shared_ratio,unsaturated,
          fiducial=None):
    """Test low- and high-edge opaque stripes in each repeated period."""
    if not all(x is True for x in (simultaneous,shared_ratio,unsaturated)):
        return dict(status="unresolved",reason="confirm timing, common gain and saturation")
    p,w = _number(period_u),_number(blocked_u)
    shift = _interval(shift_u)
    g,h = _interval(unit_ratio)
    eta,delta = _number(weight_error),_number(chromatic_error)
    if not 0<w<p<=2 or g<=0 or not 0<=eta<1 or not 0<=delta<=1:
        raise ValueError("require passive geometry, positive gain and fractional errors")
    if not -p<=shift[0]<=shift[1]<=p:
        raise ValueError("express registration within one period on either side")
    metadata = {}
    if fiducial is not None:
        risk = _number(alpha)+_number(fiducial["alpha"])
        if risk>=1 or fiducial["kind"]!=kind:
            raise ValueError("require matching provenance and total risk below one")
        marker,allowed = _fiducial(**fiducial,shift=shift)
        metadata.update(fiducial=marker,combined_risk=_span([risk])[1],
                        original_alias=shift[1]-shift[0]>=min(w,p-w))
        if not allowed:
            return dict(metadata,status=marker["status"])
        shift = allowed
    probes,raw = [],[]
    for frame in frames:
        row = dict(frame)
        probe = row.pop("probe_u")
        if "unit_ratio" in row or "stable_background" not in row:
            raise ValueError("supply separate dark pairs and one shared gain")
        raw.append(dict(row,unit_ratio=unit_ratio))
        probes.append(None if probe is None else _interval(probe))
    if not any(probes) or None not in probes:
        raise ValueError("supply both clear and patterned frames")
    audit = count_limits(source=source,kind=kind,frames=raw,alpha=alpha,
                         linear_poisson=linear_poisson)
    if audit["status"]!="bounded":
        return dict(metadata,status="incompatible",counts=audit)
    rows = []
    for probe,row in zip(probes,audit["rows"]):
        lo,hi = map(_number,_ratio(row,float(h)))
        if lo>hi:
            return dict(metadata,status="incompatible",counts=audit)
        g = max(g,lo)
        if probe is None:
            h = min(h,hi)
            continue
        a,b = probe
        if not 0<=a<b<=p:
            raise ValueError("use nonempty probe intervals within one period")
        error = min(F(1),delta+eta*max(b-a,p-b+a)/(b-a))
        rows.append((probe,lo,hi,error))
    alternatives = {key:_fit(p,w,start,rows,shift,(g,h))
                    for key,start in (("low",F(0)),("high",-w))}
    compatible = [k for k,v in alternatives.items() if v]
    # Equal translated stripe origins imply equal images under any
    # pilot code. The two unknown shifts can differ by w modulo p.
    gap = min(w,p-w)
    alias = shift[1]-shift[0]>=gap
    return dict(metadata,status="not_excluded" if compatible else "incompatible",counts=audit,
                compatible=compatible,cells=alternatives,geometric_alias=alias,
                minimum_alias_separation_u=_span([gap]))


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
