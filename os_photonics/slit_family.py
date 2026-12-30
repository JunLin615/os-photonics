"""Directional lower bound on the largest complex residual of a uniform sphere."""
import json
import sys
from math import cos, sin, radians, pi, isfinite
from functools import lru_cache
from . import solve
from .complex_gain import _real, _pair


@lru_cache(maxsize=16)
def _basis(order):
    """Cosine coefficients of normalized pi_l and tau_l by interpolation."""
    theta = [pi*(i+.5)/(order+1) for i in range(order+1)]
    p, prev = [1.] * len(theta), [0.] * len(theta)
    out = []
    for l in range(1,order+1):
        tau = [l*cos(t)*x-(l+1)*y for t,x,y in zip(theta,p,prev)]
        norm = (2*l+1)/(l*(l+1)*len(theta))
        out.append([[norm*(1 if m==0 else 2)*sum(x*cos(m*t) for x,t in zip(values,theta))
                     for m in range(l+1)] for values in (p,tau)])
        prev,p = p,[((2*l+1)*cos(t)*x-(l+1)*y)/l for t,x,y in zip(theta,p,prev)]
    return out


def _field(report, counter, angle, component, half, offset, gain):
    center = radius = index = pointing = 0j
    rem = report["amplitude_tail"]*(1+abs(counter))
    for row, basis in zip(report["terms"],_basis(len(report["terms"]))):
        for j,key in enumerate(("a","b")):
            f = row[key]
            c,r,n = (complex(*f[k]) for k in ("center","radius","index"))
            phase = 1+(-1)**(row["l"]+1+j)*counter
            w = dw = second = 0.
            for m,v in enumerate(basis[j^component]):
                h = radians(m*half)
                v *= sin(h)/h if h else 1
                t,d = radians(m*angle),radians(m*offset)
                w += v*cos(t)
                dw -= v*sin(t)*d
                second += abs(v)*d*d/2
            center += phase*w*c
            radius += phase*w*r
            index += phase*w*n
            pointing += phase*dw*c
            rem += abs(phase)*(abs(w)*f["error"]+second*abs(c)
                               +(abs(dw)+second)*(abs(r)+abs(n)+f["error"]))
    rem += gain*(abs(radius)+abs(index)+abs(pointing)+rem)
    return center,radius,index,pointing,gain*center,rem


def bound(*, source, wavelength_nm, radius_nm, radius_error_nm, n, index_radius,
          max_order, slit_half_deg, offset_limit_deg, gain_error, readings, margin, error):
    """One wavelength. Each group shares a gain disk and pointing interval."""
    if not isinstance(source,str) or not source.strip() or not readings:
        raise ValueError("expected a source and weighted readings")
    for v in (slit_half_deg,offset_limit_deg,gain_error,margin,error):
        if _real(v)<0:
            raise ValueError("negative width, prior or error")
    rows = []
    norm = 0.
    for row in readings:
        if set(row) != {"group","counter","angle_deg","channel","observed","weight"}:
            raise ValueError("unexpected reading format")
        t = row["angle_deg"]
        if not _real(slit_half_deg)+_real(offset_limit_deg) <= _real(t) <= 180-_real(slit_half_deg)-_real(offset_limit_deg):
            raise ValueError("shifted slit leaves polar range")
        group = row["group"]
        if not isinstance(group,str) or not group.strip() or row["channel"] not in ("S1","S2"):
            raise ValueError("expected group and S1 or S2")
        z,y,w = (complex(*_pair(row[k])) for k in ("counter","observed","weight"))
        norm += abs(w)
        rows.append((group,z,t,int(row["channel"]=="S2"),y,w))
    if not isfinite(norm) or not norm:
        raise ValueError("expected finite nonzero weight norm")
    case = dict(task="mie",wavelength_nm=wavelength_nm,radius_nm=radius_nm,n=n,
                max_order=max_order,counter=dict(amplitude=[0,1]),force_irradiance_W_m2=1,
                coefficient_range=dict(radius_error_nm=radius_error_nm,index_radius=index_radius))
    report = solve(case)["result"]["standing"]["coefficient_range"]
    if report["status"] != "bounded":
        return dict(source=source,status="unresolved",reason="coefficient_range")
    signal = radius = rem = 0.
    index = 0j
    angles,gains = {},{}
    for group,z,t,j,y,w in rows:
        w /= norm
        c,r,d,a,g,e = _field(report,z,t,j,slit_half_deg,offset_limit_deg,gain_error)
        signal += (w*(y-c)).real
        radius += (w*r).real
        index += w*d
        angles[group] = angles.get(group,0.)+(w*a).real
        gains[group] = gains.get(group,0j)+w*g
        rem += abs(w)*e
    cost = dict(radius=abs(radius),index=abs(index),offset=sum(map(abs,angles.values())),
                gain=sum(map(abs,gains.values())),remainder=rem)
    floor = signal-sum(cost.values())-margin
    if not isfinite(floor):
        raise ArithmeticError("nonfinite projection")
    return dict(source=source,projection=signal,cost=cost,lower=max(0.,floor),
                status="excluded" if floor>error else "unresolved")


if __name__ == "__main__":
    json.dump(bound(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
