"""Joint angle and detuning Taylor bounds for fixed power hats."""
import json
from math import isfinite, pi, radians, sin, sqrt
import sys
from .pupil_matrix import _inputs, _propagate
from .pupil_profile import Profile
from .sector_pupil import _number


class _Jet:
    """Total degree two on [-1,1]² plus a uniform absolute remainder."""

    __slots__ = "v","x","y","xx","xy","yy","error","linear","higher","radius"

    def __init__(self,v,x=0.,y=0.,xx=0.,xy=0.,yy=0.,error=0.):
        self.v,self.x,self.y = v,x,y
        self.xx,self.xy,self.yy = xx,xy,yy
        self.linear = abs(x)+abs(y)
        quad = abs(xx)+abs(xy)+abs(yy)
        self.error = error+1e-14*(1+abs(v)+self.linear+quad+error)
        self.higher = quad+self.error
        self.radius = self.linear+self.higher
        if not isfinite(self.radius):
            raise ArithmeticError("nonfinite expansion")

    def __add__(a,b):
        return _Jet(a.v+b.v,a.x+b.x,a.y+b.y,a.xx+b.xx,a.xy+b.xy,a.yy+b.yy,a.error+b.error)

    def __sub__(a,b):
        return _Jet(a.v-b.v,a.x-b.x,a.y-b.y,a.xx-b.xx,a.xy-b.xy,a.yy-b.yy,a.error+b.error)

    def __mul__(a,b):
        return _Jet(a.v*b.v,a.v*b.x+a.x*b.v,a.v*b.y+a.y*b.v,
                    a.v*b.xx+a.x*b.x+a.xx*b.v,a.v*b.xy+a.x*b.y+a.y*b.x+a.xy*b.v,
                    a.v*b.yy+a.y*b.y+a.yy*b.v,
                    abs(a.v)*b.error+abs(b.v)*a.error+a.higher*b.radius+a.linear*b.higher)

    def square(self):
        return self*self

    def _compose(a,value,slope,second,third):
        # second includes 1/2 and third bounds the third derivative divided by six.
        error = (abs(slope)*a.error+abs(second)*a.higher*(a.radius+a.linear)
                 +third*a.radius**3)
        return _Jet(value,slope*a.x,slope*a.y,
                    slope*a.xx+second*a.x*a.x,slope*a.xy+2*second*a.x*a.y,
                    slope*a.yy+second*a.y*a.y,error)

    def inverse(self):
        if self.v<=self.radius:
            raise ArithmeticError("unresolved denominator")
        return self._compose(1/self.v,-1/self.v**2,1/self.v**3,1/(self.v-self.radius)**4)

    def root(self):
        if self.v<=self.radius:
            raise ArithmeticError("cutoff")
        return self._compose(sqrt(self.v),.5/sqrt(self.v),-.125/self.v**1.5,
                             .0625/(self.v-self.radius)**2.5)

    def oscillation(self,function,derivative):
        if abs(self.v)+self.radius>1e6:
            raise ArithmeticError("large phase")
        value = function(self.v)
        return self._compose(value,derivative(self.v),-.5*value,1/6)


class QuadraticProfile(Profile):
    """Fixed anchor and offset scale. The angular interval remains continuous."""

    def __init__(self, *, source, kind, knots, center_nm, segments=1):
        super().__init__(source=source,kind=kind,knots=knots,center_nm=center_nm,
                         segments=segments,missing_fraction=0)
        if center_nm[0]!=center_nm[1]:
            raise ValueError("fixed center required")

    def components(self, *, stack, polarization, angle_deg, scale_range=(1,1), panels=16):
        layers,sub,left,right,_,_,small,large = _inputs(
            stack,polarization,angle_deg,[1,1],scale_range,panels)
        if small!=large:
            raise ValueError("fixed thickness scale required")
        first,last = sin(radians(left))**2-1e-12,sin(radians(right))**2+1e-12
        r = (last-first)/(2*panels)
        low,high = [],[]
        for pieces,variances in zip(self.hats,self.variances):
            lo,hi = 1.,0.
            try:
                for j in range(panels):
                    h = _Jet(first+(2*j+1)*r,x=r)
                    mean = _Jet(0)
                    for (mass,(a,b),spread),variance in zip(pieces,variances):
                        center = _Jet((a+b)/2,y=spread,error=(b-a)/2)
                        k = _Jet(2*pi)*_Jet(small)*center.inverse()
                        t = _propagate(layers,sub,polarization,h,k,_Jet)
                        # Linear detuning and x*y cancel for each angle.
                        # Sum before bounding the common angular coordinate.
                        moment = float(variance/_number(spread)**2)
                        term = _Jet(t.v+t.yy*moment,t.x,xx=t.xx,error=t.error)
                        mean = mean+_Jet(float(mass))*term
                    width = mean.radius+1e-9
                    lo,hi = min(lo,mean.v-width),max(hi,mean.v+width)
            except ArithmeticError:
                lo,hi = 0.,1.
            if lo>1 or hi<0:
                lo,hi = 0.,1.
            low.append(_number(max(0.,lo)))
            high.append(_number(min(1.,hi)))
        return low,high


def enclose(*,source,kind,offsets_nm,anchor_nm,segments=1,**optics):
    model = QuadraticProfile(source=source,kind=kind,center_nm=[anchor_nm]*2,
                             knots=[[x,0,1] for x in offsets_nm],segments=segments)
    low,high = model.components(**optics)
    return [[float(a),float(b)] for a,b in zip(low,high)]


if __name__=="__main__":
    print(json.dumps(enclose(**json.load(sys.stdin)),allow_nan=False))
