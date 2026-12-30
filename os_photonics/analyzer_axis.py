"""Relative and absolute analyzer roll from a separate linear optical reference."""
from fractions import Fraction
from math import cos, degrees, pi, radians, sin

from .crystal_analyzer import _angles, _finite, _intersect, _trig


_PERIOD = [[-pi/2,pi/2]]


def _interval(pair,lo,hi):
    if (not isinstance(pair,(list,tuple)) or len(pair)!=2 or not _finite(*pair)
            or not lo<=pair[0]<=pair[1]<=hi):
        raise ValueError("expected a bounded closed interval")
    return pair


def _harmonic(row):
    a,b = row["analyzer_deg"],row["reference_deg"]
    if not _finite(a,b) or max(abs(a),abs(b))>360:
        raise ValueError("expected angles in degrees within one turn")
    # Preserve exact quarter turns and complementary settings.
    quadrant,angle = divmod(2*(Fraction(str(a))-Fraction(str(b))),90)
    x,y = cos(radians(angle)),sin(radians(angle))
    return ((x,-y),(-y,-x),(-x,y),(y,x))[quadrant%4]


def _arcs(rows,contrast):
    # At relative angle d the cosine is C = u cos(2d) + v sin(2d).
    # Put r=1/contrast. Encode all inequalities as p*r <= b + C.
    low,high = contrast
    if low==0 and all(l<=.5<=h for _,(l,h) in rows):
        return _PERIOD
    if high==0:
        return []
    lower = [((1,0,0),high)]
    upper = [((1,0,0),low)] if low else []
    cuts = []
    for (u,v),(l,h) in rows:
        a,b = (float(2*Fraction(str(t))-1) for t in (l,h))
        for p,x,y in ((a,u,v),(-b,-u,-v)):
            if p>0:
                upper.append(((0,x,y),p))
            elif p<0:
                lower.append(((0,-x,-y),-p))
            else:
                cuts.append((0,-x,-y))
    # A common r exists iff every lower limit is below every upper limit.
    # Compare by cross multiplication to avoid dividing by tiny modulations.
    for x,a in lower:
        for y,b in upper:
            cuts.append(tuple(b*u-a*v for u,v in zip(x,y)))
    domain = _PERIOD
    for cut in cuts:
        domain = _intersect(domain,_angles(_trig(cut),-float("inf"),0))
        if not domain:
            break
    return domain


def _hull(test,limits=(0,1)):
    # The feasible set may be disconnected. These are just marginal extrema.
    bounds = []
    for end in (0,1):
        bad,good = limits[end],limits[1-end]
        for _ in range(34):
            t = (bad+good)/2
            if test([t,limits[1]] if end else [limits[0],t]):
                good = t
            else:
                bad = t
        bounds.append(bad)
    return bounds


def _degrees(arcs):
    return [[degrees(a),degrees(b)] for a,b in arcs]


def _absolute(arcs,reference):
    if not arcs:
        return []
    if reference is None:
        return _degrees(_PERIOD)
    lo,hi = map(radians,reference)
    shifts = [(a+lo+k*pi,b+hi+k*pi) for a,b in arcs for k in (-1,0,1)]
    return _degrees(_intersect(_PERIOD,shifts))


def compare(*,source,contrast,readings,reference_roll_deg=None):
    """Test calibrated T shares using a reference with shared angle uncertainty."""
    if (not isinstance(source,str) or not source.strip() or
            not isinstance(readings,list) or not 2<=len(readings)<=16 or
            {row["split"] for row in readings}!={"fit","holdout"}):
        raise ValueError("expected provenance and 2–16 fit and holdout rows")
    _interval(contrast,0,1)
    if reference_roll_deg is not None:
        _interval(reference_roll_deg,-90,90)
    fit,held = [],[]
    for i,row in enumerate(readings):
        record = (_harmonic(row),_interval(row["share"],0,1))
        if row["split"]=="fit":
            fit.append(record)
        else:
            held.append((i,record))
    report = dict(source=source,reference_roll_deg=reference_roll_deg,contrast=contrast)
    angles = _arcs(fit,contrast)
    if not angles:
        return dict(report,status="fit_mismatch")

    predictions = []
    for i,(axis,share) in held:
        bounds = _hull(lambda interval:_arcs(fit+[(axis,interval)],contrast))
        arcs = _arcs(fit+[(axis,share)],contrast)
        predictions.append(dict(index=i,share_hull=bounds,not_excluded=bool(arcs)))
    joint = _arcs(fit+[record for _,record in held],contrast)
    return dict(report,status="not_excluded" if joint else "holdout_mismatch",
                relative_deg=_degrees(angles),absolute_deg=_absolute(angles,reference_roll_deg),
                contrast_hull=_hull(lambda span:_arcs(fit,span),contrast),holdout=predictions,
                joint_relative_deg=_degrees(joint))


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(compare(**json.load(sys.stdin)),allow_nan=False))
