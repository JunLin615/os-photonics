"""Passive output weights for a matched signed power analyzer."""
import json
import sys
from .pupil_budget import _span
from .pupil_contrast import match, _model
from .sector_pupil import _number


def design(*,offsets_nm,scale_nm,mixture_axes,slope,curvature,response_W,
           outside_totals=(),limit=1,floor=0):
    """Minimize total detection at fixed knot differences and throughput floor."""
    n,response,extra = _model(offsets_nm,scale_nm,mixture_axes,slope,curvature,outside_totals)
    report = match(offsets_nm=offsets_nm,scale_nm=scale_nm,mixture_axes=mixture_axes,
                   slope=slope,curvature=curvature,response_W=response_W,
                   outside_totals=outside_totals,limit=limit)
    minimum = _number(floor)
    if not 0<=minimum<=1:
        raise ValueError("give a normalized throughput floor in [0,1]")
    differences = report.pop("contrast")+report.pop("outside_contrast")
    channels = []
    for d in differences:
        signed = _number(d)
        total = max(abs(signed),minimum)
        # Before any visibility loss, use the least total consistent
        # with nonnegative complementary outputs at each knot.
        channels.append(dict(sum=float(total),difference=d,
                             T=str((total+signed)/2),C=str((total-signed)/2)))
    totals = response([row["sum"] for row in channels[:n]])
    totals.extend(x*_number(row["sum"]) for x,row in zip(extra,channels[n:]))
    nominal = response([1]*n)+extra
    return dict(report,channels=channels,photon_total=_span(totals),
                component_totals=list(map(str,totals)),
                throughput=_span([x/y for x,y in zip(totals,nominal)]))


if __name__=="__main__":
    print(json.dumps(design(**json.load(sys.stdin)),allow_nan=False))
