"""Rational finite marker profile and inner/outer admissible wavelength intervals."""
from functools import lru_cache
from fractions import Fraction as F

from .pupil_budget import _span
from .pupil_response import _INVERSE, _integrate
from .sector_pupil import _interval, _number


class Profile:
    def __init__(self, offsets_nm, heights, tolerance_nm, domain):
        z = list(map(_number,offsets_nm))
        h = list(map(_number,heights))
        if (len(z)!=len(h) or len(z)<2 or any(a>=b for a,b in zip(z,z[1:]))
                or min(h)<0 or not max(h) or domain[0]+z[0]<=0):
            raise ValueError("ordered offsets, positive wavelengths and nonnegative power shape required")
        self.offsets = z
        self.weights = [v*(z[min(i+1,len(z)-1)]-z[max(0,i-1)]) for i,v in enumerate(h)]
        self.tolerance = _number(tolerance_nm)
        if self.tolerance<=0:
            raise ValueError("positive marker wavelength tolerance required")
        self.support = domain[0]+z[0],domain[1]+z[-1]

    def pieces(self,table,intervals):
        grid = [_number(x) for x,_,_ in table]
        curves = list(zip(*[(*_interval(t),*_interval(c)) for _,t,c in table]))
        # The weights include twice the area of each power hat. Common
        # normalization and 1/(hc) cancel in all probability constraints.
        @lru_cache(None)
        def sample(center,curve):
            values = _integrate(center,self.offsets,grid,curve)
            return sum(x*y for x,y in zip(values,self.weights))
        crossings = {x-y for x in grid for y in self.offsets}
        for a,b in intervals:
            edges = [a]+sorted(x for x in crossings if a<x<b)+[b]
            for left,right in zip(edges,edges[1:]):
                centers = [left+(right-left)*i/4 for i in range(5)]
                values = [[sample(z,curve) for z in centers] for curve in curves]
                controls = [[sum(c*v for c,v in zip(row,col))/36 for col in values] for row in _INVERSE]
                yield left,right,controls

    def admitted(self,table,domain,limits,gain):
        if limits is None:
            return [],[]
        g,h = gain
        a,b = limits
        outer,inner = [],[]
        for x,y,controls in self.pieces(table,[domain]):
            first,second = zip(*[((1-b)*g*t0-b*c1,a*c0-(1-a)*h*t1) for t0,t1,c0,c1 in controls])
            stack = [(x,y,first,second)]
            while stack:
                lo,hi,u,v = stack.pop()
                if min(u)>0 or min(v)>0:
                    continue
                if max(u)<=0 and max(v)<=0:
                    inner.append((lo,hi))
                    outer.append((lo,hi))
                elif hi-lo<=self.tolerance:
                    outer.append((lo,hi))
                else:
                    m = (lo+hi)/2
                    p,q = _split(u)
                    r,s = _split(v)
                    stack.extend(((lo,m,p,r),(m,hi,q,s)))
        return outer,inner

    def prediction(self,table,intervals):
        shares = []
        for _,_,controls in self.pieces(table,intervals):
            # A ratio of Bernstein polynomials with positive denominator
            # controls is a convex average of paired control ratios.
            for t0,t1,c0,c1 in controls:
                if min(t0+c1,t1+c0)<=0:
                    return [0.,1.]
                shares.extend((max(F(0),t0/(t0+c1)),min(F(1),t1/(t1+c0))))
        return _span(shares)


def _split(row):
    """De Casteljau subdivision of one quartic at its midpoint."""
    left,right = [],[]
    while row:
        left.append(row[0])
        right.append(row[-1])
        row = [(a+b)/2 for a,b in zip(row,row[1:])]
    return left,right[::-1]
