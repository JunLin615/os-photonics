"""Frequency derivatives of tangential E,H transfer over process boxes."""
from cmath import exp, sqrt
from math import expm1, isfinite, pi, radians, sin


class _Disk:
    def __init__(self, center, radius=0.):
        self.c, self.r = center, radius + 2e-15*abs(center)

    def __add__(self, b):
        return _Disk(self.c+b.c, self.r+b.r)

    def __neg__(self):
        return _Disk(-self.c, self.r)

    def __mul__(self, b):
        return _Disk(self.c*b.c, self.r*(abs(b.c)+b.r)+abs(self.c)*b.r)

    def inverse(self):
        if abs(self.c)<=self.r:
            raise ArithmeticError("possible zero")
        return _Disk(1/self.c, self.r/(abs(self.c)*(abs(self.c)-self.r)))

    def interval(self):
        if not isfinite(abs(self.c)+self.r):
            raise ArithmeticError("nonfinite derivative")
        return [self.c.imag-self.r,self.c.imag+self.r]


class _Jet:
    """Value, first derivative and second Taylor coefficient in rad/fs."""
    def __init__(self, v, d=_Disk(0.), h=_Disk(0.)):
        self.v, self.d, self.h = v,d,h

    def __add__(self, b):
        return _Jet(self.v+b.v,self.d+b.d,self.h+b.h)

    def __neg__(self):
        return _Jet(-self.v,-self.d,-self.h)

    def __mul__(self, b):
        return _Jet(self.v*b.v,self.v*b.d+self.d*b.v,
                    self.v*b.h+self.d*b.d+self.h*b.v)

    def __truediv__(self, b):
        inv = b.v.inverse()
        v = self.v*inv
        d = (self.d+-(v*b.d))*inv
        return _Jet(v,d,(self.h+-(d*b.d+v*b.h))*inv)

    def root(self):
        # On the disk excluding zero continue the center's physical root.
        # Integrating 1/(2 sqrt(z)) along a radius bounds its variation.
        floor = abs(self.v.c)-self.v.r
        if floor<=0:
            raise ArithmeticError("possible cutoff")
        v = _Disk(sqrt(self.v.c),self.v.r/(2*floor**.5))
        inv = (v+v).inverse()
        d = self.d*inv
        return _Jet(v,d,(self.h+-(d*d))*inv)

    def exponential(self):
        v = exp(self.v.c)
        value = _Disk(v,abs(v)*expm1(self.v.r))
        return _Jet(value,value*self.d,value*(self.h+_Disk(.5)*self.d*self.d))

    def log_derivative(self, second):
        inv = self.v.inverse()
        slope = self.d*inv
        return (self.h+self.h)*inv+-(slope*slope) if second else slope


def _span(a,b):
    return _Disk((a+b)/2,abs(a-b)/2)


def _transfer(indices, slopes, depths, box, pol, reflected, second):
    (a,b),(left,right) = box[:2]
    w = (a+b)/2
    omega = _Jet(_Disk(2*pi*299.792458/w,2*pi*299.792458*(1/a-1/w)),_Disk(1.))
    wavelength = _Jet(_Disk(2*pi*299.792458))/omega
    lo,hi = sorted((indices[0](w)*sin(radians(t)))**2 for t in (left,right))
    transverse2 = _Jet(_span(0 if left<=0<=right else lo,hi))
    waves = []
    for index,slope,(thin,thick) in zip(indices,slopes,depths):
        n = _Jet(_span(index(a),index(b)),slope*wavelength.d,slope*wavelength.h)
        epsilon = n*n
        q = (epsilon+-transverse2).root()
        y = q if pol=="s" else epsilon/q
        phase = _Jet(_span(thin,thick)*_Disk(1j/299.792458))*q*omega
        waves.append((y,phase))

    # Unit exit E. E,H are continuous across each interface.
    e,h = _Jet(_Disk(1.)),waves[-1][0]
    half = _Jet(_Disk(.5))
    for y,phase in reversed(waves[1:-1]):
        z = h/y
        forward = half*(e+z)*(-phase).exponential()
        reverse = half*(e+-z)*phase.exponential()
        e,h = forward+reverse,y*(forward+-reverse)
    z = h/waves[0][0]
    result = -(e+z).log_derivative(second)
    if reflected:
        result = result+(e+-z).log_derivative(second)
    return result


def slope_disks(indices, media, a, b):
    return [(_Disk(index(b))+-_Disk(index(a)))*_Disk(1/(b-a))
            if isinstance(spec,dict) else _Disk(0.) for index,spec in zip(indices,media)]


def enclose(indices, pol, box, quantity, slopes, depths):

    def evaluate(domain):
        try:
            terms = [_transfer(indices,slopes,depths(domain),domain,p,quantity.startswith("r_"),
                               quantity.endswith("fs2")) for p in pol]
            result = terms[0] if len(terms)==1 else terms[0]+-terms[1]
            return result.interval(),result.c.imag
        except ArithmeticError:
            return None,None

    outer,_ = evaluate(box)
    point,value = evaluate(tuple((sum(pair)/2,)*2 for pair in box))
    return outer,point,value
