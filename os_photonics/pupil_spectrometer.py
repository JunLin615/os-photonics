"""Fixed simultaneous complementary counts for a piecewise-linear source."""
from fractions import Fraction as F
import json
import math
import sys

from .analyzer_counts import _vertices
from .analyzer_swap import _Dark
from .analyzer_state import _axis
from .count_limits import _conditional
from .pupil_budget import _span
from .sector_pupil import _interval, _number


def _coefficients(offsets, response):
    # Integrate each normalized linear basis function times the linear
    # instrument response exactly on its adjacent spectral segments.
    values = []
    for i,x in enumerate(offsets):
        mass = area = F(0)
        for j in (i-1,i+1):
            if 0 <= j < len(offsets):
                length = abs(offsets[j]-x)
                mass += length*(2*response[i]+response[j])/3
                area += length
        values.append(mass/area)
    return values


def _plane(values, upper):
    if len(values)>4:
        return tuple(x-upper for x in values)
    # Eliminate the final normalized basis weight. Fix unused coordinates
    # to zero so the same 3D rational vertex enumeration covers 2–4 knots.
    axis = [x-values[-1] for x in values[:-1]]
    return (*axis,*([F(0)]*(3-len(axis))),upper-values[-1])


def _domain(n):
    if n>4:
        return []
    cuts = []
    for i in range(3):
        axis = tuple(F(i==j) for j in range(3))
        cuts.append((*(-x for x in axis),F(0)))
        if i >= n-1:
            cuts.append((*axis,F(0)))
    cuts.append((F(1),F(1),F(1),F(1)))
    return cuts


def _clip_simplex(cuts, n):
    # A vertex stores every tight inequality, including coordinate
    # faces. Clip edges only. Two vertices span an edge iff their
    # smallest common face contains no other vertex.
    # Store primitive integer rays while clipping. All cuts are
    # homogeneous and a positive ray scale cannot change their signs.
    vertices = {tuple(int(i==j) for j in range(n)): ((1<<n)-1)^(1<<i) for i in range(n)}
    for k,plane in enumerate(cuts,n):
        multiple = math.lcm(*(x.denominator for x in plane))
        weights = tuple(int(x*multiple) for x in plane)
        distances = {p:sum(a*b for a,b in zip(p,weights)) for p in vertices}
        inside = [p for p,d in distances.items() if d<0]
        outside = [p for p,d in distances.items() if d>0]
        keep = {p:active | (1<<k if distances[p]==0 else 0)
                for p,active in vertices.items() if distances[p]<=0}
        if not keep:
            return []
        # Each facet has a bitset of incident vertices. Intersect
        # bitsets to count vertices on a candidate common face.
        incidence = [0]*k
        for i,mask in enumerate(vertices.values()):
            while mask:
                bit = mask & -mask
                incidence[bit.bit_length()-1] |= 1<<i
                mask ^= bit
        for a in inside:
            for b in outside:
                common = vertices[a]&vertices[b]
                if bin(common).count("1") < n-2:
                    continue
                mask = common
                face = (1<<len(vertices))-1
                while mask:
                    bit = mask & -mask
                    face &= incidence[bit.bit_length()-1]
                    mask ^= bit
                if bin(face).count("1")!=2:
                    continue
                left,right = distances[a],distances[b]
                ray = tuple(right*x-left*y for x,y in zip(a,b))
                divisor = math.gcd(*ray)
                keep[tuple(v//divisor for v in ray)] = common | (1<<k)
        vertices = keep
    return sorted(tuple(F(x,total) for x in ray) for ray in vertices for total in [sum(ray)])


def _masses(cuts, n):
    if n>4:
        return _clip_simplex(cuts,n)
    return [(*v[:n-1],1-sum(v)) for v in _vertices(cuts)]


def _photons(offsets, efficiency, anchor):
    # For a triangular basis on a half-segment the normalized moments
    # of t in [0,1] with density 2(1-t) are E[t]=1/3 and E[t²]=1/6.
    # Integrate wavelength times detection probability, up to hc.
    values = []
    for i,x in enumerate(offsets):
        mass = area = F(0)
        for j in (i-1,i+1):
            if 0 <= j < len(offsets):
                dx = offsets[j]-x
                a = anchor+x
                b = efficiency[i]
                dy = efficiency[j]-b
                mass += abs(dx)*(a*b+(a*dy+b*dx)/3+dx*dy/6)
                area += abs(dx)
        values.append(mass/area)
    return values


def _bounds(row, offsets, threshold, anchor, states, indices, blocked, share_bounds=None):
    fields = {"id","T","C","split","gain_ratio"}
    analyzer = None
    if "analyzer_quv" in row:
        if states is None or anchor is None:
            raise ValueError("a polarized frame needs photon calibration and basis states")
        analyzer = _axis(row["analyzer_quv"])
        fields.add("analyzer_quv")
    fields.update({"response"} if anchor is None else {"efficiency_T","efficiency_C"})
    if (set(row) != fields or
            any(type(k) is not int or not 0 <= k <= 10**12 for k in (row["T"],row["C"]))):
        raise ValueError("provide raw integers and one calibrated complementary pair")
    g,h = _interval(row["gain_ratio"])
    if g <= 0:
        raise ValueError("expected positive gain")
    if anchor is None:
        response = [_interval(r) for r in row["response"]]
        if len(response)!=len(offsets) or any(x<0 or y>1 for x,y in response):
            raise ValueError("expected one bounded response per knot")
        t0,t1 = (_coefficients(offsets, side) for side in zip(*response))
        c0,c1 = [1-x for x in t1],[1-x for x in t0]
    else:
        left,right = row["efficiency_T"],row["efficiency_C"]
        if len(left)!=len(offsets) or len(right)!=len(offsets):
            raise ValueError("expected two efficiencies per knot")
        curves = []
        for x,y in zip(left,right):
            l,r = _interval(x)
            s,t = _interval(y)
            if analyzer is not None:
                if min(l,s)<=0 or max(r,t)>1:
                    raise ValueError("expected positive conditional detection efficiencies")
                curves.append((l,r,s,t))
                continue
            if min(l,s)<0 or max(r,t)>1 or not 0<l+s<=1:
                raise ValueError("require passive efficiencies and a positive total floor")
            # Ratio extrema choose the lowest complementary endpoint.
            curves.append((l,min(r,1-s),s,min(t,1-l)))
        t0,t1,c0,c1 = (_photons(offsets,side,anchor) for side in zip(*curves))
        t0,t1,c0,c1 = ([v[i] for i in indices] for v in (t0,t1,c0,c1))
        if analyzer is not None:
            shares = [(1+sum(x*y for x,y in zip(analyzer,state)))/2 for state in states]
            lower,upper = (shares,shares) if share_bounds is None else share_bounds(analyzer,states)
            t0,t1 = ([x*f for x,f in zip(side,values)] for side,values in ((t0,lower),(t1,upper)))
            c0,c1 = ([x*(1-f) for x,f in zip(side,values)] for side,values in ((c0,upper),(c1,lower)))
    if blocked is None:
        limits = tuple(map(F,_conditional(row["T"],row["C"],threshold)))
    else:
        net = blocked.add(row)
        limits = blocked.probability(net) if net else None
    return (t0,c1),(t1,c0),g,h,limits


def _cuts(lower,upper,g,h,limits):
    t0,c1 = lower
    t1,c0 = upper
    if limits is None:
        return [_plane([F(1)]*len(t0),F(0))],None
    a,b = limits
    lo,hi = a/(a+(1-a)*h),b/(b+(1-b)*g)
    planes = [_plane([(1-hi)*x-hi*y for x,y in zip(t0,c1)],F(0)),
              _plane([lo*y-(1-lo)*x for x,y in zip(t1,c0)],F(0))]
    return planes,_span([lo,hi])


def _witness(blocked, calibrated, size):
    # This search uses one shared background pair. Midpoints of the
    # two extreme calibration curves preserve passivity at every knot.
    offsets = {}
    for port,(a,b) in blocked.off.items():
        high = min(b,min(pair[port][1] for pair in blocked.on.values()))
        if high<a:
            return None
        offsets[port] = ((a+high)/2,)*2
    rows = {}
    cuts = _domain(size)
    for key,(lower,upper,gain) in calibrated.items():
        net = blocked.net(key,offsets)
        curves = [[(a+b)/2 for a,b in zip(x,y)] for x,y in zip(lower,upper)]
        planes,_ = _cuts(curves,curves,gain,gain,blocked.probability(net))
        cuts.extend(planes)
        rows[key] = (net,curves,gain)
    points = _masses(cuts,size)
    if not points:
        return None
    point = points[0]
    replay = {}
    for key,(net,curves,gain) in rows.items():
        t,c = [sum(a*b for a,b in zip(values,point)) for values in curves]
        rates = (gain*t,c)
        flux = max(a/r if r else F(0) for (a,b),r in zip(net,rates))
        means = {}
        for port,r in zip(("T","C"),rates):
            value = offsets[port][0]+flux*r
            low,high = blocked.on[key][port]
            if not low<=value<=high:
                raise ArithmeticError("invalid raw count witness")
            means[port] = float(value)
        replay[key] = dict(scale=float(flux),gain=float(gain),means=means)
    return dict(dark_mean={k:float(v[0]) for k,v in offsets.items()},frames=replay,
                masses=list(map(float,point)))


def _share(curves, point):
    t,c = (sum(a*b for a,b in zip(values,point)) for values in curves)
    return t/(t+c)


def compare(*, source, kind, offsets_nm, frames, alpha, simultaneous, independent_dark_free,
            unsaturated, fixed_shape, complete_support, photon_anchor_nm=None,
            basis_stokes=None, mixture_axes=None, dark=None, stable_poisson_dark=False, outside=None):
    """Fit normalized source masses and predict held shares from raw pairs."""
    if (not isinstance(source,str) or not source.strip() or kind not in ("synthetic","measured")
            or not 1e-12 <= _number(alpha)<1):
        raise ValueError("declare provenance, kind and family risk")
    report = dict(source=source, kind=kind, alpha=alpha, offsets_nm=offsets_nm)
    if dark is None:
        declared = independent_dark_free is True and stable_poisson_dark is False
    else:
        declared = independent_dark_free is False and stable_poisson_dark is True
    support = complete_support is True if outside is None else complete_support is False
    if not all(flag is True for flag in (simultaneous,declared,unsaturated,fixed_shape,support)):
        return dict(report,status="unresolved",reason="count or spectral assumptions")
    offsets = list(map(_number,offsets_nm))
    anchor = None
    if photon_anchor_nm is not None:
        anchor = _number(photon_anchor_nm)
        if anchor<=0 or any(anchor+x<=0 for x in offsets):
            raise ValueError("positive calibration wavelengths required")
        report["photon_anchor_nm"] = photon_anchor_nm
    missing = 0
    if outside is not None:
        if anchor is None or set(outside)!={"max_fraction","max_lambda_efficiency_nm"}:
            raise ValueError("require photon calibration and bounded outside response")
        missing = outside["max_fraction"]
        fraction = _number(missing)
        cap = _number(outside["max_lambda_efficiency_nm"])
        if not 0<=fraction<1 or cap<0:
            raise ValueError("require positive in-band power and nonnegative response ceiling")
        extra = cap*fraction/(1-fraction)
        report["outside"] = outside
    n = len(offsets)
    if not 2<=n<=4 or any(x>=y for x,y in zip(offsets,offsets[1:])):
        raise ValueError("the 3D vertex solver supports 2–4 ordered knots")
    if (not isinstance(frames,list) or not 2<=len(frames)<=32 or
            {r["split"] for r in frames}!={"fit","holdout"}):
        raise ValueError("require 2–32 fixed fit and held pairs")
    indices = list(range(n))
    states = None
    if mixture_axes is not None:
        if basis_stokes is not None or anchor is None or len(mixture_axes)!=2:
            raise ValueError("use two candidate Stokes states with a photon anchor")
        indices = [i for i in range(n) for _ in range(2)]
        states = [_axis(row) for _ in range(n) for row in mixture_axes]
        report["mixture_axes"] = mixture_axes
    if basis_stokes is not None:
        states = [_axis(row) for row in basis_stokes]
        if len(states)!=n:
            raise ValueError("one normalized Q,U,V per spectral knot")
        report["basis_stokes"] = basis_stokes
    threshold = math.log(2*len(frames)/alpha)
    size = len(indices)
    fit,held = _domain(size),[]
    observed,calibrated = {},{}
    core = _domain(size)
    blocked = _Dark(dark,len(frames),alpha) if dark is not None else None
    for row in frames:
        key = row["id"]
        if not isinstance(key,str) or not key.strip() or key in observed:
            raise ValueError("require unique IDs")
        lo,hi,g,h,limits = _bounds(row,offsets,threshold,anchor,states,indices,blocked)
        if blocked is not None:
            calibrated[key] = (lo,hi,(g+h)/2)
        if outside is not None:
            # The mass rays normalize the in-band power. For a lower
            # share put all unmodeled response in C, for an upper in T.
            if blocked is None:
                core.extend(_cuts(lo,hi,g,h,limits)[0])
            lo = (lo[0],[c+extra for c in lo[1]])
            hi = ([t+extra for t in hi[0]],hi[1])
        planes,observed[key] = _cuts(lo,hi,g,h,limits)
        if row["split"] == "fit":
            fit.extend(planes)
        else:
            held.append((key,lo,hi,planes))
    report["observed"] = observed
    if blocked is not None:
        report.update(blocked.describe())
    vertices = _masses(fit,size)
    if not vertices:
        return dict(report,status="fit_mismatch")
    joint = fit.copy()
    predictions = []
    for key,lo,hi,planes in held:
        span = _span([_share(side,v) for v in vertices for side in (lo,hi)])
        predictions.append(dict(id=key,share=span,not_excluded=bool(_masses(fit+planes,size))))
        joint.extend(planes)
    accepted = _masses(joint,size)
    # Homogeneous integer weights survive JSON exactly as decimal strings.
    rays,components = [],[]
    for point in vertices:
        common = math.lcm(*(x.denominator for x in point))
        weights = [int(x*common) for x in point]
        components.append([str(x) for x in weights])
        rays.append([str(sum(w for j,w in zip(indices,weights) if j==i)) for i in range(n)])
    if mixture_axes is not None:
        report["component_rays"] = components
    profile = dict(source=source,kind=kind,knots=[[x,0,1] for x in offsets_nm],
                   missing_fraction=missing,mass_rays=rays)
    status = "not_excluded" if accepted else "holdout_mismatch"
    masses = list(map(float,accepted[0])) if accepted else None
    if blocked is not None and accepted:
        witness = _witness(blocked,calibrated,size)
        report["witness"] = witness
        masses = witness["masses"] if witness else None
        if not witness:
            status = "unresolved"
            report["reason"] = "no shared dark witness at midpoint calibration"
    if outside is not None and accepted:
        # Relaxed endpoints need not describe any one physical tail.
        # Only certify consistency using a spectrum with no tail.
        if blocked is None:
            points = _masses(core,size)
            masses = list(map(float,points[0])) if points else None
        if masses is None:
            status = "unresolved"
            report["reason"] = "no joint witness found at zero outside power"
        else:
            report["joint_outside_fraction"] = 0
    return dict(report,status=status,holdout=predictions,profile=profile,joint_masses=masses)


if __name__ == "__main__":
    print(json.dumps(compare(**json.load(sys.stdin)),allow_nan=False))
