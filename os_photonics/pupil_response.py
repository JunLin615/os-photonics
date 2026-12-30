"""Photon response for moving source hats and an absolute detector calibration."""
from bisect import bisect_right
from fractions import Fraction as F
import json
import sys

from .analyzer_state import _axis
from .pupil_budget import _span
from .pupil_roll import _sweep
from .sector_pupil import _interval, _number


# Inverse quartic Bernstein evaluation matrix at 0, 1/4, 1/2, 3/4, 1,
# multiplied by 36.
_INVERSE = ((36,0,0,0,0),(-39,144,-108,48,-9),(26,-128,240,-128,26),
            (-9,48,-108,144,-39),(0,0,0,0,36))


def _integrate(center, offsets, grid, values):
    knots = [center+x for x in offsets]
    result = [F(0)]*len(knots)
    for i,(a,b) in enumerate(zip(knots,knots[1:])):
        cuts = [a]+[x for x in grid if a<x<b]+[b]
        for start,stop in zip(cuts,cuts[1:]):
            j = bisect_right(grid,start)-1
            slope = (values[j+1]-values[j])/(grid[j+1]-grid[j])
            # Simpson is exact here for wavelength times two linear factors.
            for weight,wl in ((1,start),(4,(start+stop)/2),(1,stop)):
                eta = values[j]+slope*(wl-grid[j])
                factor = weight*(stop-start)*wl*eta/(6*(b-a))
                result[i] += factor*(b-wl)
                result[i+1] += factor*(wl-a)
    return [2*x/(knots[min(i+1,len(knots)-1)]-knots[max(0,i-1)])
            for i,x in enumerate(result)]


def _enclose(offsets, center, curve, panels):
    a,b = center
    grid = [_number(x) for x,_,_ in curve]
    limits = [_interval([low,high]) for _,low,high in curve]
    if (len(grid)<2 or grid[0]<=0 or grid[0]>a+offsets[0] or grid[-1]<b+offsets[-1]
            or any(x>=y for x,y in zip(grid,grid[1:]))
            or any(l<0 or h>1 for l,h in limits)):
        raise ValueError("require increasing positive calibration grid covering the full source and efficiencies in [0,1]")
    # All integration limits are constant or affine in center between
    # crossings. The integrated cubic is at most quartic on each piece.
    breaks = [a]+sorted({x-y for x in grid for y in offsets if a<x-y<b})+[b]
    bounds = []
    for values,extreme in zip(zip(*limits),(min,max)):
        samples = {}
        controls = []
        for left,right in zip(breaks,breaks[1:]):
            for i in range(panels):
                centers = [left+(right-left)*(4*i+j)/(4*panels) for j in range(5)]
                for z in centers:
                    if z not in samples:
                        samples[z] = _integrate(z,offsets,grid,values)
                matrix = [samples[z] for z in centers]
                for row in _INVERSE:
                    controls.append([sum(w*x for w,x in zip(row,col))/36 for col in zip(*matrix)])
        bounds.append([max(F(0),extreme(col)) for col in zip(*controls)])
    return list(zip(*bounds))


def _domain(offsets_nm,center_nm,panels):
    offsets = list(map(_number,offsets_nm))
    center = _interval(center_nm)
    if (not 2<=len(offsets)<=4 or any(a>=b for a,b in zip(offsets,offsets[1:]))
            or min(center[0],center[0]+offsets[0])<=0 or type(panels) is not int or panels<1):
        raise ValueError("require ordered source offsets, positive wavelengths and panel count")
    return offsets,center


def coefficients(*, offsets_nm, center_nm, curve, panels=1):
    """Return one interval in nm per normalized hat, before analyzer and gain."""
    offsets,center = _domain(offsets_nm,center_nm,panels)
    return [_span(pair) for pair in _enclose(offsets,center,curve,panels)]


def _shares(arcs, visibility, pad):
    # V does not rotate. Apply visibility to the whole analyzer vector.
    def bounds(analyzer, states):
        x,y,z = analyzer
        lower,upper = [],[]
        for q,u,v in states:
            projections = [max(F(-1),min(F(1),_number(t)+z*v))
                           for t in _sweep(x,y,q,u,arcs)]
            values = [(c*t+1)/2 for t in projections for c in visibility]
            lower.append(max(F(0),min(values)-pad))
            upper.append(min(F(1),max(values)+pad))
        return lower,upper
    return bounds


def _absolute(row, offsets, interval, states, dark, share_bounds):
    fields = {"id","T","C","split","T_curve","C_curve","gain_ratio"}
    g,h = _interval(row["gain_ratio"])
    if g<=0 or set(row)-{"analyzer_quv"}!=fields:
        raise ValueError("require two absolute efficiency curves and positive gain")
    left,right = row["T_curve"],row["C_curve"]
    if "analyzer_quv" not in row:
        # With no analyzer use directly calibrated passive port efficiencies.
        if (len(left)!=len(right) or any(x!=y or _interval(a)[1]+_interval(b)[1]>1
                for (x,*a),(y,*b) in zip(left,right))):
            raise ValueError("require paired knots and passive efficiency boxes")
        lower = upper = [F(1)]*len(states)
        c_lower = c_upper = lower
    else:
        if any(_interval(pair)[0]<=0 for _,*pair in left+right):
            raise ValueError("positive conditional efficiency floors required")
        axis = _axis(row["analyzer_quv"])
        if share_bounds is None:
            lower = upper = [(1+sum(x*y for x,y in zip(axis,s)))/2 for s in states]
        else:
            lower,upper = share_bounds(axis,states)
        c_lower,c_upper = ([1-y for y in side] for side in (upper,lower))
    bounds = []
    for curve,a,b in ((left,lower,upper),(right,c_lower,c_upper)):
        values = _enclose(offsets,_interval(interval),curve,1)
        bounds.append(([values[i//2][0]*x for i,x in enumerate(a)],
                       [values[i//2][1]*x for i,x in enumerate(b)]))
    (t0,t1),(c0,c1) = bounds
    if "analyzer_quv" not in row and any(x+y<=0 for x,y in zip(t0,c0)):
        raise ValueError("require positive total response floors")
    net = dark.add(row)
    return (t0,c1),(t1,c0),g,h,dark.probability(net) if net else None


def candidate(*, result, id, analyzer_quv, T_curve, C_curve, outside_nm, gain_ratio,
              center_nm=None, panels=1):
    """Convert calibrated prospective settings for pupil_decision or pupil_followup."""
    audit = result["spectrum"]
    if center_nm is None:
        center_nm = result["center_nm"]
    offsets,center = _domain(audit["offsets_nm"],center_nm,panels)
    a,b = _interval(result["center_nm"])
    g,h = _interval(gain_ratio)
    if center[0]>a or center[1]<b or g<=0:
        raise ValueError("cover all fitted centers with positive gain")
    if set(outside_nm)!=set(audit["bands"][1:]):
        raise ValueError("supply effective response intervals for each outside band")
    analyzer = _axis(analyzer_quv)
    states = [_axis(x) for x in audit["mixture_axes"]]
    if "alignment" in audit:
        bounds = _shares(audit["alignment"]["absolute_deg"],_interval(audit["visibility"]),F("1e-11"))
        shares = list(zip(*bounds(analyzer,states)))
    else:
        shares = [((1+sum(x*y for x,y in zip(analyzer,state)))/2,)*2 for state in states]
    t,c = [],[]
    for (l,r),(s,u) in zip(_enclose(offsets,center,T_curve,panels),_enclose(offsets,center,C_curve,panels)):
        for low,high in shares:
            t.append((g*l*low,h*r*high))
            c.append((s*(1-high),u*(1-low)))
    for band in audit["bands"][1:]:
        left,right = outside_nm[band]
        l,r = _interval(left)
        t.append((g*l,h*r))
        c.append(_interval(right))
    if any(min(x,y)<0 or x+y<=0 for (x,_),(y,_) in zip(t,c)):
        raise ValueError("need nonnegative responses and positive total floors")
    return dict(id=id,T=[_span(pair) for pair in t],C=[_span(pair) for pair in c])


if __name__=="__main__":
    request = json.load(sys.stdin)
    print(json.dumps((candidate if "result" in request else coefficients)(**request),allow_nan=False))
