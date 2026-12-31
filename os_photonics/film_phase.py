"""Independent local phase derivatives by scaled characteristic matrices."""
import cmath
import json
import math
import sys
from dataclasses import dataclass


@dataclass(frozen=True)
class _D:
    """Value and first two derivatives with respect to omega in rad/fs."""
    v: complex
    d: complex = 0
    dd: complex = 0

    def __add__(self,b):
        b = _lift(b)
        return _D(self.v+b.v,self.d+b.d,self.dd+b.dd)

    __radd__ = __add__

    def __neg__(self):
        return _D(-self.v,-self.d,-self.dd)

    def __sub__(self,b):
        return self+(-b)

    def __rsub__(self,b):
        return -self+b

    def __mul__(self,b):
        b = _lift(b)
        return _D(self.v*b.v,self.d*b.v+self.v*b.d,
                  self.dd*b.v+2*self.d*b.d+self.v*b.dd)

    __rmul__ = __mul__

    def __truediv__(self,b):
        b = _lift(b)
        v = self.v/b.v
        d = (self.d-v*b.d)/b.v
        return _D(v,d,(self.dd-2*d*b.d-v*b.dd)/b.v)

    def __rtruediv__(self,b):
        return _lift(b)/self

    def root(self):
        q = cmath.sqrt(self.v)
        if q.imag < 0:
            q = -q
        if not q:
            raise ValueError("cutoff")
        d = self.d/(2*q)
        return _D(q,d,(self.dd-2*d*d)/(2*q))

    def exp(self):
        p = cmath.exp(self.v)
        return _D(p,p*self.d,p*(self.dd+self.d*self.d))


def _lift(x):
    return x if isinstance(x,_D) else _D(x)


def _number(x):
    if type(x) not in (float,int) or not math.isfinite(x):
        raise ValueError("finite real expected")
    return x


def _eps(n,w):
    if isinstance(n,dict):
        if not n["source"].strip():
            raise ValueError("missing material source")
        if "model" not in n:
            rows = n["samples"]
            if not rows or any(_number(x)<=0 or _number(a)<=0 or _number(b)<0 for x,a,b in rows):
                raise ValueError("invalid index table")
            if any(u[0]>=v[0] for u,v in zip(rows,rows[1:])):
                raise ValueError("unordered table")
            for (x,a,b),(y,c,d) in zip(rows,rows[1:]):
                if x<w.v<y:
                    index = complex(a,b)+(w-x)*(complex(c-a,d-b)/(y-x))
                    return index*index
            raise ValueError("outside table or at material knot")
        lo,hi = n["valid_nm"]
        value = _D(_number(n.get("epsilon_inf",1)))
        if not 0<_number(lo)<w.v<_number(hi) or value.v<=0 or not n["terms"]:
            raise ValueError("outside open validity range or invalid material")
        for term in n["terms"]:
            if n["model"]=="sellmeier":
                B,C = map(_number,term)
                if lo*lo<=C<=hi*hi:
                    raise ValueError("material pole in range")
                value += B*w*w/(w*w-C)
            elif n["model"]=="lorentz":
                f,x,g = map(_number,term)
                if min(f,x,g)<=0:
                    raise ValueError("passive oscillator required")
                r = x/w
                value += f/(1-r*r-1j*g*r)
            else:
                raise ValueError("unknown dispersion")
        if value.v.imag==0 and value.v.real<=0:
            raise ValueError("positive real index required")
        return value
    a,b = n if isinstance(n,list) else (n,0)
    if _number(a)<=0 or _number(b)<0:
        raise ValueError("passive index required")
    return _D(complex(a,b)**2)


def solve(*, wavelength_nm, polarization, substrate_n, incident_n=1, angle_deg=0,
          layers=(), amplitude_floor=1e-14):
    if _number(wavelength_nm)<=0 or abs(_number(angle_deg))>=90 or polarization not in ("s","p"):
        raise ValueError("invalid illumination")
    if _number(amplitude_floor)<0:
        raise ValueError("negative floor")
    c = 299.792458
    frequency = _D(2*math.pi*c/wavelength_nm,1)
    w = 2*math.pi*c/frequency
    w = _D(wavelength_nm,w.d,w.dd)
    front = _eps(incident_n,w)
    if front.v.imag:
        raise ValueError("transparent incidence required")
    transverse = front*math.sin(math.radians(angle_deg))**2

    def mode(e):
        q = (e-transverse).root()
        return q, q if polarization=="s" else e/q

    _, entrance = mode(front)
    _, exit_y = mode(_eps(substrate_n,w))
    u,v,p = _D(1),exit_y,_D(1)
    steps = []
    for layer in reversed(layers):
        d = _number(layer["thickness_nm"])
        if d<0 or set(layer)!={"n","thickness_nm"}:
            raise ValueError("require n and nonnegative thickness_nm")
        q,y = mode(_eps(layer["n"],w))
        # Multiply each characteristic matrix by exp(i delta) to avoid
        # exponentially growing intermediate factors in opaque films.
        factor = (1j*frequency*q*d/c).exp()
        a,b = (1+factor*factor)*.5,(1-factor*factor)*.5
        # Keep the local thickness derivative applied to the incident-side
        # continuation from the exit. The common arbitrary scale cancels.
        g = 1j*frequency*q/c
        du = g*factor*factor*(u-v/y)
        dv = -y*du
        u,v,p = a*u+b*v/y,b*y*u+a*v,p*factor
        scale = max(abs(u.v),abs(v.v))
        steps.append((a,b,y,g,du/scale,dv/scale,scale))
        u,v,p = u/scale,v/scale,p/scale
    denominator = entrance*u+v
    r,t = (entrance*u-v)/denominator,2*entrance*p/denominator

    def port(a):
        data = dict(amplitude=[a.v.real,a.v.imag])
        if abs(a.v)<=amplitude_floor:
            return dict(data,status="undefined_phase",phase_rad=None,gd_fs=None,gdd_fs2=None)
        slope = a.d/a.v
        return dict(data,status="computed",phase_rad=cmath.phase(a.v),
                    gd_fs=slope.imag,gdd_fs2=(a.dd/a.v-slope*slope).imag)

    result = dict(status="computed",r=port(r),t=port(t),R=abs(r.v)**2,
                  T=abs(t.v)**2*exit_y.v.real/entrance.v.real)
    # Two rows propagate from the entrance. Their contractions give
    # mixed thickness/frequency derivatives in linear work for all layers.
    rows = [(entrance,_D(1)),(entrance,_D(-1))]
    gradients = []
    for a,b,y,g,du,dv,scale in reversed(steps):
        den, num = [x*du+z*dv for x,z in rows]
        common = den/denominator
        dr = num/denominator-r*common
        dt = t*(g-common)
        def sensitivity(value, derivative):
            data = dict(amplitude_per_nm=[derivative.v.real,derivative.v.imag])
            if abs(value.v)<=amplitude_floor:
                return dict(data, phase_rad_per_nm=None,gd_fs_per_nm=None,gdd_fs2_per_nm=None)
            local = derivative/value
            return dict(data,phase_rad_per_nm=local.v.imag,gd_fs_per_nm=local.d.imag,
                        gdd_fs2_per_nm=local.dd.imag)
        gradients.append(dict(r=sensitivity(r,dr),t=sensitivity(t,dt),
                              R_per_nm=2*(r.v.conjugate()*dr.v).real,
                              T_per_nm=2*(t.v.conjugate()*dt.v).real*exit_y.v.real/entrance.v.real))
        rows = [((x*a+z*b*y)/scale,(x*b/y+z*a)/scale) for x,z in rows]
    result["layer_gradients"] = gradients
    json.dumps(result,allow_nan=False)
    return result


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
