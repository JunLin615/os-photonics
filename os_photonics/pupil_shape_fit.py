"""Joint reciprocal amplitude, quadratic calibration and one shape mode."""
from fractions import Fraction as F
import json
import sys

from .pupil_budget import _span
from .pupil_common import _curves, _ranges
from .pupil_meter import _compare
from .pupil_outer import _columns
from .pupil_shape import Study as Fixed
from .pupil_shape_line import _line_counts, _support
from .pupil_spectrometer import _masses
from .pupil_standard import _calibrate
from .sector_pupil import _interval, _number


def _box_vertices(box,planes):
    # Map [l,h] to four simplex coordinates in [0,1/4] and one slack.
    # Each plane is (normal, upper) and the slack absorbs the offset.
    cuts = [tuple(F(i==j)-F(1,4) for i in range(5)) for j in range(4)]
    for normal,upper in planes:
        offset = sum(a*l for a,(l,h) in zip(normal,box))-upper
        cuts.append(tuple([offset+4*a*(h-l) for a,(l,h) in zip(normal,box)]+[offset]))
    return sorted({tuple(l+4*t*(h-l) for t,(l,h) in zip(v,box)) for v in _masses(cuts,5)})


def _calibration(primary,lines,shape,prior):
    report,rows = _line_counts(**lines)
    if not rows:
        return report,[]
    audit,fit,joint = _calibrate(**primary)
    if audit["status"]!="not_excluded":
        return dict(report,status=audit["status"]),[]
    def delta(x):
        return sum(b*x**i for i,b in enumerate(shape))
    if any(delta(_number(row["x"])) for row in primary["frames"]):
        raise ValueError("require a shape null at all primary standards")
    a,b = _interval(primary["amplitude"])
    box = [(1/b,1/a),_interval(primary["slope"]),_interval(primary.get("curvature",[0,0])),prior]
    for name,cuts in (("fit",fit),("joint",joint)):
        # Divide every primary plane by A>0, using variables 1/A,d,c,t.
        planes = [((-v,q,r,F(0)),-p) for p,q,r,v in cuts]
        for use,key,x,l,h in rows:
            if use=="fit" or name=="joint":
                planes.extend([((l,-x,-x*x,-delta(x)),F(1)),
                               ((-h,x,x*x,delta(x)),F(-1))])
        points = _box_vertices(box,planes)
        if not points:
            return dict(report,status="fit_mismatch" if name=="fit" else "holdout_mismatch"),[]
        report[name+"_vertices"] = [list(map(str,p)) for p in points]
        report[name+"_scale"] = _span([v[-1] for v in points])
        if name=="fit":
            report["holdout"] = [dict(id=key,ratio=_span([
                (1+d*x+c*x*x+t*delta(x))/u for u,d,c,t in points]))
                for use,key,x,_,_ in rows if use=="holdout"]
    return dict(report,status="compatible"),points


class Study(Fixed):
    def enclose(self,*,analyzer,swap,common_distribution,common_response,coefficients,scale,lines):
        base = self.assess(analyzer=analyzer,swap=swap,common_distribution=common_distribution,
                           common_response=common_response)
        edges = base.get("swap",{}).get("joint_odds_endpoints")
        if not edges:
            return dict(status="unresolved",reason="need nominal readout")
        risk = _number(base["combined_risk"])+_number(lines["risk"])
        if lines["kind"]!=self.kind or risk>=1 or not 3<=len(coefficients)<=9:
            raise ValueError("match provenance, reserve line risk and use 3 to 9 coefficients")
        raw = list(map(_number,coefficients))
        audit,points = _calibration(self._calibration,lines,raw,_interval(scale))
        report = dict(lines=audit,combined_risk=_span([risk])[1],status="unresolved")
        if not points:
            return dict(report,status=audit["status"])
        required,_ = _ranges(edges,_interval(swap["visibility"]))
        # All meter cuts are affine in d,c,t. Evaluate four basis
        # columns once and combine them at every calibration vertex.
        def column(d,c,t):
            shape = [t*x for x in raw]
            curves = _curves(self._meter,analyzer,base["transfer"]["model"],[(d,c)],shape)
            def read(rows,guard):
                return next(_columns(rows+[(curves,*required)],guard,1))
            return _compare(**self._meter,region=[(d,c)],shape=shape,cut_reader=read)
        basis = [column(*(F(i==j) for j in range(3))) for i in (-1,0,1,2)]
        columns = []
        for u,d,c,t in points:
            if not self._passive(d,c,[a*t for a in raw]):
                return dict(report,reason="passivity not established")
            columns.append([[a+d*(b-a)+c*(q-a)+t*(h-a) for a,b,q,h in zip(*rows)]
                            for rows in zip(*basis)])
        return _support(columns,analyzer,report)


def solve(*,meter,calibration,panels=1,**options):
    return Study(meter=meter,calibration=calibration,panels=panels).enclose(**options)


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
