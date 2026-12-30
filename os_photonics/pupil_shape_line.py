"""Bound a continuous scalar shape correction using independent reference lines."""
from fractions import Fraction as F
import json
import sys

from .analyzer_swap import _Dark
from .pupil_budget import _span
from .pupil_common import _curves, _ranges
from .pupil_meter import _compare
from .pupil_meter_lines import _ray
from .pupil_outer import _bound, _columns
from .pupil_shape import Study as Fixed
from .pupil_spectrometer import _masses
from .sector_pupil import _interval, _number


def _line_counts(*,source,kind,risk,frames,independent,stable_response,stable_dark,
           simultaneous,unsaturated,independent_poisson,power_monitor):
    if (not isinstance(source,str) or not source.strip() or not 1e-12<=_number(risk)<1
            or not 2<=len(frames)<=32 or {r["split"] for r in frames}!={"fit","holdout"}):
        raise ValueError("require source, risk, fitted and held reference lines")
    if not all(x is True for x in (independent,stable_response,stable_dark,simultaneous,
                                  unsaturated,independent_poisson,power_monitor)):
        return dict(status="unresolved"),None
    seen = set()
    cuts = []
    counts = {}
    for row in frames:
        x = _number(row["x"])
        key = row["id"]
        dark = _Dark(row["dark"],1,risk/len(frames))
        if (abs(x)>1 or not isinstance(key,str) or not key.strip() or key in seen or dark.key in seen
                or set(row)!={"id","split","x","T","C","dark"}):
            raise ValueError("use distinct IDs and |x|<=1")
        seen.update((key,dark.key))
        net = dark.add(row)
        counts[key] = dark.describe()
        if not net or net[1][0]<=0:
            return dict(status="unresolved",reason="need positive references"),None
        (p,q),(u,v) = net
        cuts.append((row["split"],key,x,p/v,q/u))
    return dict(source=source,kind=kind,risk=risk,counts=counts),cuts


def _lines(a,d,c,shape,prior,**lines):
    report,rows = _line_counts(**lines)
    if not rows:
        return report,None
    cuts = []
    for split,key,x,l,h in rows:
        base = a*(1+d*x+c*x*x)
        slope = a*sum(b*x**i for i,b in enumerate(shape))
        cuts.append((split,key,base,slope,l,h))
    l,h = prior
    for split in ("fit","holdout"):
        for use,key,base,slope,lo,hi in cuts:
            if split!=use:
                continue
            if slope:
                x,y = sorted(((lo-base)/slope,(hi-base)/slope))
                l,h = max(l,x),min(h,y)
            elif not lo<=base<=hi:
                return dict(report,status=split+"_mismatch"),None
            if l>h:
                return dict(report,status=split+"_mismatch"),None
        if split=="fit":
            report.update(fit=_span((l,h)),holdout=[
                dict(id=key,ratio=_span([base+slope*t for t in (l,h)]))
                for use,key,base,slope,_,_ in cuts if use=="holdout"])
    return dict(report,status="compatible",joint=_span((l,h))),(l,h)


class Study(Fixed):
    def enclose(self,*,analyzer,swap,common_distribution,common_response,point,
                coefficients,scale,lines=None):
        base = self.assess(analyzer=analyzer,swap=swap,common_distribution=common_distribution,
                           common_response=common_response)
        edges = base.get("swap",{}).get("joint_odds_endpoints")
        if not edges:
            return dict(status="unresolved",reason="need nominal readout")
        prior = _interval(scale)
        raw = list(map(_number,coefficients))
        for t in prior:
            status,values = self._validate(point,coefficients,multiplier=t)
            if status!="valid":
                return dict(status=status)
        a,d,c,_ = values
        risk = _number(base["combined_risk"])
        report = dict(status="unresolved")
        interval = prior
        if lines is not None:
            risk += _number(lines["risk"])
            if lines["kind"]!=self.kind or risk>=1:
                raise ValueError("match provenance and reserve reference risk")
            audit,interval = _lines(a,d,c,raw,prior,**lines)
            report.update(lines=audit)
            if interval is None:
                return dict(report,status=audit["status"])
        report.update(combined_risk=_span([risk])[1],scale=_span(interval))
        required,_ = _ranges(edges,_interval(swap["visibility"]))
        columns = []
        for t in interval:
            shape = [t*x for x in raw]
            curves = _curves(self._meter,analyzer,base["transfer"]["model"],[(d,c)],shape)
            def read(rows,guard):
                return next(_columns(rows+[(curves,*required)],guard,1))
            columns.append(_compare(**self._meter,region=[(d,c)],shape=shape,cut_reader=read))
        return _support(columns,analyzer,report)


def _support(columns,analyzer,report):
    # Necessary power hull from coefficient minima across both ends.
    loose = [tuple(map(min,zip(*rows))) for rows in zip(*columns)]
    weights = list(map(_number,analyzer["response_W"]))
    vertices = _masses(loose,len(weights))
    if not vertices:
        return dict(report,status="common_mismatch")
    rays = [(r,sum(r)) for r in map(_ray,vertices)]
    bounds = [_bound(columns,vertices,rays,[sign*x for x in weights]) for sign in (1,-1)]
    if any(x is None for x in bounds):
        return report
    lo,hi = bounds[0][0],-bounds[1][0]
    if lo>hi:
        return dict(report,status="common_mismatch")
    return dict(report,status="outer_only",residual_W=_span([lo,hi]),
                certificates=[b[1] for b in bounds])


def solve(*,meter,calibration,panels=1,**options):
    return Study(meter=meter,calibration=calibration,panels=panels).enclose(**options)


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
