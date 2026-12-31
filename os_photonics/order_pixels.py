"""Finite rectangular flux windows for mutually coherent grating illuminations."""
import cmath
import json
import math
import sys
from .order_meter import _number, _pair, _unit, condition
from .order_spectrum import read_grid


def _cross(a,b):
    return [a[i]*b[j]-a[j]*b[i] for i,j in ((1,2),(2,0),(0,1))]


def _dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def _sinc(x):
    return math.sin(x)/x if x else 1.


def _field(o,amplitude,index,w):
    # Jones amplitudes carry normal flux. Scale E,H so Re(E x H*) is W/m².
    d = o["direction"]
    p,s = [_dot([_pair(z) for z in row],amplitude) for row in o["jones"]]
    scale = math.sqrt(index*abs(d[2]))
    e = [(p*x+s*y)/scale for x,y in zip(o["p_axis"],o["s_axis"])]
    h = [index*x.conjugate() for x in _cross(d,e)]
    return [2*math.pi*index*x/w for x in d],e,h


def _pixel(waves,side,*,center_nm,size_nm,u,v):
    center = list(map(_number,center_nm))
    a,b = map(_number,size_nm)
    u,v = [_unit(list(map(_number,d)),3) for d in (u,v)]
    normal = _cross(u,v)
    sign = 1 if side=="T" else -1
    if (len(center)!=3 or min(a,b)<=0 or abs(_dot(u,v))>1e-10 or
            sign*center[2] < (a*abs(u[2])+b*abs(v[2]))/2):
        raise ValueError("use orthogonal axes and a window entirely on the outgoing side")
    def terms(diagonal):
        for i,(k,e,_) in enumerate(waves):
            for j,(q,_,h) in enumerate(waves):
                if (i==j)!=diagonal:
                    continue
                diff = [x-y for x,y in zip(k,q)]
                phase = cmath.exp(1j*_dot(diff,center))
                weight = _sinc(a*_dot(diff,u)/2)*_sinc(b*_dot(diff,v)/2)
                yield (_dot(normal,_cross(e,h))*phase).real*weight
    direct,cross = [a*b*1e-18*math.fsum(terms(flag)) for flag in (True,False)]
    return dict(diagonal_W=direct,interference_W=cross,signed_W=direct+cross)


def read(table,*,wavelength_nm,beams,side,pixels):
    """Sum propagating orders and directions coherently at one vacuum wavelength."""
    if (table["schema"]!="os-photonics/order-grid/1" or side not in ("R","T")
            or not beams or not pixels):
        raise ValueError("supply a grid, side, beams and pixels")
    base = table["knots"][0]["input"]
    index = base.get("incident_n" if side=="R" else "substrate_n",1)
    az = base.get("azimuth_deg",0)
    waves,checks = [],[]
    for beam in beams:
        if set(beam)!={"angle_deg","azimuth_deg","ps_sqrt_W_m2"}:
            raise ValueError("expected incidence angles and complex normal-flux amplitudes")
        w,a,z = condition(wavelength_nm,beam["angle_deg"],beam["azimuth_deg"])
        p,s = map(_pair,beam["ps_sqrt_W_m2"])
        item = read_grid(table,w,a) if z==az else dict(status="outside",orders=[])
        checks.append({k:v for k,v in item.items() if k!="orders"})
        waves.extend(_field(o,[p,s],index,w) for o in item["orders"] if o["side"]==side)
    ok = all(c["status"] in ("exact","interpolated") for c in checks)
    return dict(source=table["source"],side=side,wavelength_nm=wavelength_nm,checks=checks,
                status="computed" if ok else "unresolved",
                pixels=[_pixel(waves,side,**pixel) for pixel in pixels] if ok else None)


if __name__=="__main__":
    with open(sys.argv[1],encoding="utf8") as f:
        json.dump(read(json.load(f),**json.load(sys.stdin)),sys.stdout,allow_nan=False)
