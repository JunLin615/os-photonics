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


def _clip(interval, pairs):
    """Intersect with (1-r)*a + r*b <= 0 for every pair."""
    lo,hi = interval
    for a,b in pairs:
        if a<b:
            hi = min(hi,a/(a-b))
        elif a>b:
            lo = max(lo,a/(a-b))
        elif a>0:
            return None
        if lo>hi:
            return None
    return lo,hi


class Mixture:
    """One stationary power fraction shared across all marker exposures."""

    def __init__(self, first, second, fraction, tolerance_nm, domain, box_nm=None):
        self.shapes = [Profile(**s,tolerance_nm=tolerance_nm,domain=domain) for s in (first,second)]
        self.support = min(s.support[0] for s in self.shapes),max(s.support[1] for s in self.shapes)
        self.tolerance = self.shapes[0].tolerance
        self.box = _number(box_nm) if box_nm is not None else None
        if self.box is not None and self.box<self.tolerance:
            raise ValueError("box width must be at least tolerance_nm")
        self.fraction = _interval(fraction)
        if self.fraction[0]<0 or self.fraction[1]>1:
            raise ValueError("second power fraction must be in [0,1]")
        for shape in self.shapes:
            area = sum(shape.weights)
            shape.weights = [v/area for v in shape.weights]

    def _edges(self,domain,rows):
        a,b = domain
        knots = {_number(x) for table,_,_ in rows for x,_,_ in table}
        cuts = {x-y for x in knots for shape in self.shapes for y in shape.offsets}
        edges = [a]+sorted(z for z in cuts if a<z<b)+[b]
        return list(zip(edges,edges[1:]))

    def boxes(self,domain,rows):
        if any(limits is None for _,limits,_ in rows):
            return [],[]
        edges = self._edges(domain,rows)
        curves = []
        for table,_,_ in rows:
            for shape in self.shapes:
                curves.append(shape.pieces(table,edges))
        outer,inner = [],[]
        for (x,y),pieces in zip(edges,zip(*curves)):
            constraints = []
            for i,(_, (a,b), (g,h)) in enumerate(rows):
                for func in (lambda t,l,c,d: (1-b)*g*t-b*d,
                             lambda t,l,c,d: a*c-(1-a)*h*l):
                    constraints.append(tuple([func(*v) for v in piece[2]]
                                             for piece in pieces[2*i:2*i+2]))
            stack = [(x,y,constraints)]
            while stack:
                lo,hi,terms = stack.pop()
                # For fixed r, blend the two separate minima for a lower
                # bound. Nonpositive blended controls suffice for inclusion.
                allowed = _clip(self.fraction,((min(u),min(v)) for u,v in terms))
                if allowed is None:
                    continue
                certain = _clip(allowed,(pair for u,v in terms for pair in zip(u,v)))
                if (certain and (self.box is None or hi-lo<=self.box)) or hi-lo<=self.tolerance:
                    outer.append((lo,hi,*allowed))
                    if certain:
                        inner.append((lo,hi,*certain))
                    continue
                left,right = [],[]
                for u,v in terms:
                    p,q = _split(u)
                    r,s = _split(v)
                    left.append((p,r))
                    right.append((q,s))
                mid = (lo+hi)/2
                stack.extend(((lo,mid,left),(mid,hi,right)))
        return outer,inner

    def prediction(self,table,boxes):
        shares = []
        for lo,hi,a,b in boxes:
            edges = self._edges((lo,hi),[(table,None,None)])
            curves = [s.pieces(table,edges) for s in self.shapes]
            for (_,_,left),(_,_,right) in zip(*curves):
                for u,v in zip(left,right):
                    for r in (a,b):
                        t0,t1,c0,c1 = [(1-r)*x+r*y for x,y in zip(u,v)]
                        if min(t0+c1,t1+c0)<=0:
                            return [0.,1.]
                        shares.extend((max(F(0),t0/(t0+c1)),min(F(1),t1/(t1+c0))))
        return _span(shares)
