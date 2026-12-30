"""Raw two-port measurements of a stationary core Stokes spectrum."""
from fractions import Fraction as F
import json
import sys

from .analyzer_swap import _Dark
from .pupil_budget import _span
from .pupil_contrast import _basis
from .pupil_meter_lines import Outside, _ratios
from .pupil_moments import _inputs,_moment,_report,_rows,_vertices
from .pupil_spectrometer import _domain,_masses,_plane
from .sector_pupil import _interval,_number


def _free_vertices(n,conditions,extra):
    # For each signed inequality, componentwise minima over detector
    # vertices give a necessary cut. At fixed calibration it is exact.
    faces = _domain(n)+extra
    for curves,lo,hi in conditions:
        for sign,limit in ((1,hi),(-1,lo)):
            vectors = [[sign*(x-limit*y) for x,y in zip(num,den)] for num,den in curves]
            faces.append(_plane([min(row) for row in zip(*vectors)],F(0)))
    return _masses(faces,n)


def _ratio(pair,weights):
    num,den = pair
    return sum(x*w for x,w in zip(num,weights))/sum(y*w for y,w in zip(den,weights))


def _compare(*,region=None,joint_constraints=(),shape=(),cut_reader=None,collect=None,tail=None,extrema=False,source,kind,offsets_nm,mixture_axes,knot_fractions,scale_nm,anchor_nm,
            compensation_nm,response_W,frames,risk,stationary,core_only,independent_poisson,
            stable_dark,simultaneous,unsaturated,balanced_gain,fixed_W=0,outside=None):
    """Predict held shares and test all frames at one common power allocation."""
    if (kind not in ("synthetic","measured") or not 1e-12<=_number(risk)<1 or
            not 2<=len(frames)<=32 or {r["split"] for r in frames}!={"fit","holdout"}):
        raise ValueError("require kind, family risk and fitted and held counts")
    report = dict(source=source,kind=kind,risk=risk,counts={})
    if outside is not None and (core_only is not False or knot_fractions is not None or compensation_nm is None):
        raise ValueError("specify outside lines with free powers and compensated efficiency")
    if not all(x is True for x in (stationary,core_only is True or outside is not None,independent_poisson,stable_dark,simultaneous,unsaturated,balanced_gain)):
        return dict(report,status="unresolved",reason="unconfirmed meter assumptions")
    external = None
    free = knot_fractions is None
    if free:
        weights = list(map(_number,response_W))
        if len(weights)!=2*len(offsets_nm):
            raise ValueError("provide two signed responses per knot")
        def vertices_for(rows,joint=False):
            extra = (external.joint if joint else external.fit) if external else []
            return _free_vertices(len(weights),rows,extra)
    else:
        fractions,weights = _inputs(offsets_nm,knot_fractions,response_W)
        def vertices_for(rows,joint=False):
            return _vertices(fractions,rows)
    anchor,scale = _number(anchor_nm),_number(scale_nm)
    z = list(map(_number,offsets_nm))
    if (anchor+min(z)<=0 or max(map(abs,z))>scale or scale<=0 or
            region is None and compensation_nm is not None and not 0<_number(compensation_nm)<=anchor+min(z)):
        raise ValueError("require positive wavelengths and passive compensated efficiencies")
    if outside is not None:
        total = _number(risk)+_number(outside["guard_risk"])
        if total>=1:
            raise ValueError("reserve independent guard risk")
        external = Outside(**outside,kind=kind,floor=anchor+min(z),ceiling=anchor+max(z),
                           normalization=_number(compensation_nm),settings=[row["id"] for row in frames],
                           size=len(weights))
        report.update(guard=external.report,combined_risk=_span([total])[1])
        if not external.valid:
            return dict(report,status="unresolved",reason="unconfirmed guard assumptions")
        if tail:
            for reading in outside["responses"].values():
                efficiency = next(iter(reading.values()))[0]
                peak = max(efficiency) if isinstance(efficiency,(tuple,list)) else efficiency
                if _number(peak)*tail.peak>1:
                    raise ValueError("nonpassive outside efficiency over scale prior")
            tail.lift(external,len(weights))
        weights.extend(external.weights)
    nodes = [x/scale for x in z]
    def coefficients(row):
        k = row["order"]
        if type(k) is not int or not 0<=k<=(3 if region or compensation_nm is None else 4):
            raise ValueError("use orders 0–3 or up to 4 for ideal compensation")
        item = dict(order=k,component=row["component"],interval=[-1,1])
        def vector(order):
            return next(_rows(offsets_nm,mixture_axes,source=source,scale_nm=scale_nm,
                              limits=[dict(item,order=order)]))[0]
        if shape:
            # A fixed detector perturbation known to vanish at every
            # standard. Apply it to both numerator and denominator.
            if not free or region is None or tail:
                raise ValueError("use free calibrated powers with fixed outside responses")
            if row["component"]=="contrast":
                if k!=0:
                    raise ValueError("contrast accepts order zero")
                moments = list(_basis(nodes,mixture_axes,row["contrast"],len(shape)-1))
            else:
                moments = [[value*_moment(nodes,i//2,m+k) for m in range(len(shape))]
                           for i,value in enumerate(vector(0))]
            curves = []
            for d,c in region:
                coeff = list(shape)
                coeff[0] += 1
                coeff[1] += d
                coeff[2] += c
                num = [sum(a*b for a,b in zip(coeff,basis)) for basis in moments]
                den = [sum(a*_moment(nodes,i,m) for m,a in enumerate(coeff))
                       for i in range(len(nodes)) for _ in range(2)]
                if external:
                    u,v = external.curves[row["id"]]
                    num.extend(u)
                    den.extend(v)
                curves.append((num,den))
            return curves,F(0)
        if row["component"]=="contrast":
            if not free or k!=0 or not isinstance(source,str) or not source.strip():
                raise ValueError("use free powers, a source and order zero for contrast")
            base,extra,quad = zip(*_basis(nodes,mixture_axes,row["contrast"]))
        else:
            base = vector(k)
            if free:
                extra = vector(k+1)
                quad = vector(k+2) if region else [0]*len(base)
        if free:
            curves = []
            for d,c in region or [(scale/anchor if compensation_nm is None else F(0),F(0))]:
                num = [x+d*y+c*z for x,y,z in zip(base,extra,quad)]
                den = [1+d*_moment(nodes,i,1)+c*_moment(nodes,i,2)
                       for i in range(len(nodes)) for _ in range(2)]
                if external:
                    u,v = external.curves[row["id"]]
                    num.extend(u)
                    den.extend(v)
                curves.append((num,den))
            return curves,F(0)
        if region is not None:
            mean,second = [sum(m*_moment(nodes,i,order) for i,m in enumerate(fractions)) for order in (1,2)]
            extra,quad = vector(k+1),vector(k+2)
            def shifted(pair):
                d,c = pair
                return [(x+d*y+c*z)/(1+d*mean+c*second) for x,y,z in zip(base,extra,quad)]
            center = shifted(tuple(sum(col)/len(region) for col in zip(*region)))
            # Normalizing by a positive affine denominator writes every
            # interior vector as a convex combination of vertex vectors.
            pad = max(sum(m*max(abs(c[j]-center[j]) for j in (2*i,2*i+1))
                          for i,m in enumerate(fractions)) for c in map(shifted,region))
            return center,pad
        if compensation_nm is not None:
            return base,F(0)
        # Flat total efficiency gives photon rather than power moments.
        denominator = anchor+scale*sum(m*_moment(nodes,i,1) for i,m in enumerate(fractions))
        return [(anchor*x+scale*y)/denominator for x,y in zip(base,vector(k+1))],F(0)

    seen = set()
    fitted,held = [],[]
    rows = []
    for row in frames:
        key = row["id"]
        dark = _Dark(row["dark"],1,risk/len(frames))
        v,w = _interval(row["visibility"])
        fields = {"id","split","T","C","dark","visibility","component","order"}
        if row["component"]=="contrast":
            fields.add("contrast")
        if (not isinstance(key,str) or not key.strip() or key in seen or dark.key in seen or v<=0 or w>1
                or set(row)!=fields):
            raise ValueError("need unique calibrated pairs, positive visibility and balanced gains")
        seen.update((key,dark.key))
        net = dark.add(row)
        report["counts"][key] = dark.describe()
        values,pad = coefficients(row)
        if net:
            a,b = dark.probability(net)
            possible = [(2*p-1)/factor for p in (a,b) for factor in (v,w)]
            lo,hi = min(possible)-pad,max(possible)+pad
        else:
            lo,hi = F(1),F(-1)
        cut = values,lo,hi
        if row["split"]=="fit":
            fitted.append(cut)
        else:
            held.append((key,cut,v,w,pad))
        rows.append((key,values,net,v,w))

    if cut_reader:
        if not free or tail or len(weights)<=4:
            raise ValueError("cut projection requires at least five free powers and fixed tails")
        return cut_reader(fitted+[item[1] for item in held],external.joint if external else [])
    vertices = vertices_for(fitted)
    if not vertices:
        return dict(report,status="fit_mismatch")
    physical = [tail.project(p) for p in vertices] if tail else vertices
    if collect is not None:
        collect.update(physical)
        prediction = None
    else:
        prediction = _report(source,physical,[] if free else fitted,weights[:-1] if tail else weights,_number(fixed_W))
    if free:
        report["knot_bounds"] = [_span([p[i]+p[i+1] for p in vertices]) for i in range(0,2*len(z),2)]
        if external:
            report["guard_holdout"] = external.predict(vertices)
            report["outside_bounds"] = [_span([p[i] for p in physical]) for i in range(2*len(z),len(physical[0]))]
        if prediction is not None:
            for key in ("minimum","maximum"):
                del prediction[key]["moments"]
    def dot(values,point):
        return sum(x*y for x,y in zip(values,point))
    forecasts = []
    for key,(values,_,_),v,w,pad in held:
        if free:
            readings = _ratios(values,vertices)
        else:
            readings = (dot(values,p) for p in vertices)
        shares = [(1+c*r)/2 for r in readings for c in (v,w)]
        forecasts.append(dict(id=key,share=_span([max(F(0),min(shares)-pad*w/2),
                                                  min(F(1),max(shares)+pad*w/2)])))
    joint = vertices_for(fitted+[item[1] for item in held]+list(joint_constraints),joint=True)
    report.update(fit=prediction,holdout=forecasts)
    if region is not None and len(region)>1:
        return dict(report,status="unresolved" if joint else "holdout_mismatch")
    if not joint:
        return dict(report,status="holdout_mismatch")
    def trace(point):
        outcome = {}
        replay = {}
        for key,values,net,v,w in rows:
            q = _ratio(values[0],point) if free else dot(values,point)
            if q:
                low,high = sorted((2*p-1)/q for p in _Dark.probability(net))
                v,w = max(v,low),min(w,high)
            contrast = (v+w)/2
            p = (1+contrast*q)/2
            limits = [(a/r,b/r) for r,(a,b) in zip((p,1-p),net) if r]
            low,high = max(a for a,b in limits),min(b for a,b in limits)
            if low>high or v>w:
                raise ArithmeticError("invalid count witness")
            brightness = round((low+high)/2,12)
            if not low<=brightness<=high:
                brightness = min((low,high),key=lambda x:x.denominator.bit_length())
            replay[key] = dict(visibility=str(contrast),share=str(p),brightness=str(brightness))
        if tail:
            outcome["tail_scale"] = tail.witness(point)
            point = tail.project(point)
        return dict(outcome,powers=list(map(str,point)),replay=replay)
    if extrema:
        # Optical weights on the two scale endpoints coincide. This is
        # an inner evidence set at this specific core calibration.
        def watts(point):
            return _number(fixed_W)+dot(weights,point)
        edges = [select(joint,key=watts) for select in (min,max)]
        report["joint_extrema"] = [dict(trace(p),residual_W=str(watts(p))) for p in edges]
    sample = trace(joint[0])
    sample["joint_weights"] = sample.pop("powers")
    return dict(report,status="not_excluded",**sample)


def compare(**kwargs):
    """Fit one idealized compensated or flat detector model."""
    return _compare(region=None,**kwargs)


if __name__=="__main__":
    print(json.dumps(compare(**json.load(sys.stdin)),allow_nan=False))
