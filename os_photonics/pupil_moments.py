"""Hard calibration of joint spectral and polarization moments in the core."""
from fractions import Fraction as F
from math import comb

from .analyzer_state import _axis
from .pupil_budget import _span
from .sector_pupil import _interval,_number


def _moment(nodes,i,k):
    # On each neighboring segment the hat mass is proportional to
    # length. Measured from its peak, local t has density 2(1-t).
    x = nodes[i]
    total = length = F(0)
    for j in (i-1,i+1):
        if 0<=j<len(nodes):
            d = nodes[j]-x
            total += abs(d)*sum(comb(k,m)*x**(k-m)*d**m*2/((m+1)*(m+2)) for m in range(k+1))
            length += abs(d)
    return total/length


def _rows(offsets_nm,mixture_axes,*,source,scale_nm,limits):
    scale = _number(scale_nm)
    nodes = [_number(x)/scale for x in offsets_nm] if scale>0 else []
    axes = [_axis(axis) for axis in mixture_axes]
    if (not isinstance(source,str) or not source.strip() or len(axes)!=2 or not 2<=len(nodes)<=4
            or any(a>=b for a,b in zip(nodes,nodes[1:])) or not limits):
        raise ValueError("supply provenance, positive scale, ordered knots, two axes and moment limits")
    for row in limits:
        k = row["order"]
        component = row["component"]
        low,high = _interval(row["interval"])
        if type(k) is not int or not 0<=k<=4 or component not in ("I","Q","U","V"):
            raise ValueError("use Stokes I,Q,U,V and order 0 through 4")
        factors = [F(1),F(1)] if component=="I" else [axis["QUV".index(component)] for axis in axes]
        yield [_moment(nodes,i,k)*factor for i in range(len(nodes)) for factor in factors],low,high


def coefficients(*,offsets_nm,mixture_axes,**moments):
    """Return outward per-component moment coefficients in power-vertex order."""
    return [[_span([x]) for x in values] for values,_,_ in _rows(offsets_nm,mixture_axes,**moments)]


def cuts(spectrometer,outside,moments):
    if moments is None:
        return []
    result = []
    for values,low,high in _rows(spectrometer["offsets_nm"],spectrometer["mixture_axes"],**moments):
        # The homogeneous inequalities multiply by core power. Missing
        # core power is allowed and supplies no normalized observation.
        result.extend((tuple(x-high for x in values)+(F(0),)*outside,
                       tuple(low-x for x in values)+(F(0),)*outside))
    return result
