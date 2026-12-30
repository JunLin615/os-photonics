"""Paired S1/S2 receiver directions from the null model alone."""
import json
import sys
from math import isfinite

from .complex_gain import _pair, _real
from .slit_family import _coefficients, _field


def _pair_list(z):
    return [z.real,z.imag]


def directions(*, wavelength_nm, radius_nm, n, max_order, radius_error_nm, index_radius,
               slit_half_deg, offset_limit_deg, gain_error, pairs):
    """Find real projections orthogonal to nominal gain and pointing variations."""
    if not pairs or min(map(_real,(slit_half_deg,offset_limit_deg,gain_error)))<0:
        raise ValueError("expected pairs and nonnegative bounds")
    edge = _real(slit_half_deg)+_real(offset_limit_deg)
    report = _coefficients(wavelength_nm,radius_nm,n,max_order,radius_error_nm,index_radius)
    if report["status"] != "bounded":
        return dict(status="unresolved",reason="coefficient_range")
    out = []
    for pair in pairs:
        if set(pair) != {"counter","angle_deg"} or not edge <= _real(pair["angle_deg"]) <= 180-edge:
            raise ValueError("supply only the counter amplitude and in-range angle")
        z = complex(*_pair(pair["counter"]))
        fields = [_field(report,z,pair["angle_deg"],j,slit_half_deg,offset_limit_deg,gain_error)
                  for j in (0,1)]
        x,y = fields
        norm = abs(x[0])+abs(y[0])
        if not isfinite(norm) or not norm:
            out.append(dict(status="unresolved",reason="zero_center"))
            continue
        w = (y[0]/norm,-x[0]/norm)
        def project(k):
            return w[0]*x[k]+w[1]*y[k]
        slope = project(3)
        if not isfinite(abs(slope)):
            raise ArithmeticError("nonfinite pointing derivative")
        # When the slope vanishes both quadratures are free. Pick the real one.
        rotation = 1j*slope.conjugate()/abs(slope) if slope else 1
        w = tuple(rotation*v for v in w)
        out.append(dict(status="computed",weights=list(map(_pair_list,w)),
                        radius=project(1).real,index=_pair_list(project(2)),
                        offset=abs(project(3).real),gain=abs(project(4)),
                        remainder=sum(abs(v)*f[5] for v,f in zip(w,fields))))
    return dict(status="computed" if all(p["status"]=="computed" for p in out)
                else "unresolved",pairs=out)


if __name__ == "__main__":
    json.dump(directions(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
