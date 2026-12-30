"""Normalized piecewise-linear source power with interval knot heights."""
from fractions import Fraction as F
from .pupil_matrix import paired
from .sector_pupil import _interval, _number
from .pupil_budget import _span


def _ratio(bounds, values, sign):
    # At an extremum choose upper weights on the better side of
    # the optimum ratio. Test every possible sorted prefix.
    numerator = sum(lo*v for (lo,_),v in zip(bounds,values))
    denominator = sum(lo for lo,_ in bounds)
    if not denominator:
        # Any one active knot can carry all in-band power.
        return (max if sign > 0 else min)(v for (_,upper),v in zip(bounds,values) if upper)
    best = numerator/denominator
    for v,(lo,hi) in sorted(zip(values,bounds),reverse=sign > 0):
        numerator += (hi-lo)*v
        denominator += hi-lo
        trial = numerator/denominator
        if sign*(trial-best) > 0:
            best = trial
    return best


class Profile:
    """A continuous radiance density represented by linear hat functions."""

    def __init__(self, *, source, kind, knots, missing_fraction, center_nm, offset_scale=(1,1), mass_rays=None, segments=1):
        if (not isinstance(source,str) or not source.strip() or kind not in ("synthetic","measured")
                or not isinstance(knots,list) or len(knots)<2):
            raise ValueError("provide source provenance, kind and at least two knots")
        if type(segments) is not int or segments < 1:
            raise ValueError("positive integer basis subdivisions required")
        offsets, limits = [], []
        for x,lo,hi in knots:
            x = _number(x)
            pair = _interval([lo,hi])
            if (offsets and x <= offsets[-1]) or pair[0]<0:
                raise ValueError("require increasing offsets and nonnegative ordered heights")
            offsets.append(x)
            limits.append(pair)
        self.missing = _number(missing_fraction)
        centers, scales = _interval(center_nm), _interval(offset_scale)
        if (not 0 <= self.missing <= 1 or not any(hi for _,hi in limits) or scales[0] <= 0
                or min(c+x*s for c in centers for x in offsets for s in scales) <= 0):
            raise ValueError("require a positive in-band normalization, wavelengths and offset scale")
        self.vertices = []
        if mass_rays is not None:
            if (not isinstance(mass_rays,list) or not mass_rays or
                    any(pair != (0,1) for pair in limits)):
                raise ValueError("normalized mass rays use [0,1] knot placeholders")
            for ray in mass_rays:
                if (not isinstance(ray,list) or len(ray) != len(knots) or
                        not all(isinstance(x,str) and x.isascii() and x.isdecimal() for x in ray)):
                    raise ValueError("use one nonnegative integer string per knot")
                masses = list(map(int,ray))
                total = sum(masses)
                if not total:
                    raise ValueError("zero spectral mass ray")
                self.vertices.append(tuple(F(x,total) for x in masses))
        self.weights, self.hats, self.variances = [], [], []
        for i,x in enumerate(offsets):
            # A knot contributes a triangular basis on each adjacent segment.
            pieces = []
            variances = []
            for j in (i-1,i+1):
                if not 0 <= j < len(offsets):
                    continue
                step = (offsets[j]-x)/segments
                for k in range(segments):
                    # Linear shape on this subsegment has endpoint heights
                    # left/N and right/N. Retain its area and first moment.
                    left, right = segments-k, segments-k-1
                    fraction = F(left+2*right,3*(left+right))
                    second = F(left+3*right,6*(left+right))
                    variances.append(step**2*(second-fraction**2))
                    centroid = x+step*(k+fraction)
                    extent = abs(step)*max(fraction,1-fraction)
                    middle = _span([c+centroid*s for c in centers for s in scales])
                    radius = _span([extent*scales[1]])[1]
                    pieces.append((abs(step)*(left+right)/(2*segments),middle,radius))
            area = sum(p[0] for p in pieces)
            self.weights.append(tuple(area*y for y in limits[i]))
            self.variances.append(variances)
            self.hats.append([(mass/area,c,r) for mass,c,r in pieces])

    def components(self, **optics):
        low, high = [], []
        for (_,upper), pieces in zip(self.weights,self.hats):
            a = b = F(0)
            if upper:
                for mass,center,radius in pieces:
                    # The first centered moment vanishes for a triangular
                    # half-hat. Use the same Taylor remainder as a pair.
                    if radius < center[0]:
                        lo,hi = paired(center_nm=center, excursion_nm=radius, **optics)
                    else:
                        lo,hi = 0.,1.
                    a += mass*_number(lo)
                    b += mass*_number(hi)
            low.append(a)
            high.append(b)
        return low,high

    def bounds(self, **optics):
        low,high = self.components(**optics)
        if self.vertices:
            a = min(sum(w*x for w,x in zip(v,low)) for v in self.vertices)
            b = max(sum(w*x for w,x in zip(v,high)) for v in self.vertices)
        else:
            a,b = _ratio(self.weights,low,-1),_ratio(self.weights,high,1)
        return (1-self.missing)*a, self.missing+(1-self.missing)*b


def enclose(*, profile, center_nm, offset_scale=(1,1), segments=1, **optics):
    """Enclose the normalized band-averaged T of a constant transparent stack."""
    model = Profile(**profile,center_nm=center_nm,offset_scale=offset_scale,segments=segments)
    return _span(model.bounds(**optics))


if __name__ == "__main__":
    import json
    import sys
    print(json.dumps(enclose(**json.load(sys.stdin)), allow_nan=False))
