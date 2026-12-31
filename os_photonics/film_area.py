"""Registered polygonal products under nonuniform incoherent illumination."""
from itertools import combinations
from math import fsum

from . import film_map as fm, film_profile
from .finite_aperture import _number


def register(unit, plan):
    plate = unit["plate"]
    x,y = unit["x_mm"],unit["y_mm"]
    for edges in (x,y):
        if len(edges)<2 or not all(map(_number,edges)) or any(a>=b for a,b in zip(edges,edges[1:])):
            raise ValueError("strictly increasing plate edges required")
    frames = unit["frames"]
    if len(frames)!=len(plan["thickness_nm"][plate]):
        raise ValueError("one affine chamber frame per deposition")
    polygon = None
    if "contour_mm" in unit:
        from shapely.geometry import Polygon, box
        shell,*holes = unit["contour_mm"]
        if any(len(pt)!=2 or not all(map(_number,pt))
               for ring in (shell,*holes) for pt in ring):
            raise ValueError("finite planar contour vertices required")
        polygon = Polygon(shell,holes)
        if (not polygon.is_valid or polygon.area<=0
                or not box(x[0],y[0],x[-1],y[-1]).covers(polygon)):
            raise ValueError("valid contour inside the full grid required")
    curves = None
    if "ellipses_mm" in unit:
        if polygon is not None:
            raise ValueError("choose one boundary")
        curves = film_profile.ellipses(unit["ellipses_mm"],x,y)
    moments = []
    cells = {}
    area = []
    for bottom,top in zip(y,y[1:]):
        for left,right in zip(x,x[1:]):
            a,b,v,w = left,right,bottom,top
            rect = a,b,v,w
            size = (b-a)*(w-v)
            m = [size,size/2,size/2,size/4]
            if curves:
                m = film_profile.curved(curves,rect)
            if polygon is not None:
                piece = polygon.intersection(box(a,v,b,w))
                m = film_profile.polygon(piece,rect) if piece.area else [0.]*4
                m[0] = piece.area
                if piece.area:
                    a,v,b,w = piece.bounds
            moments.append(m)
            if not m[0]:
                area.append(0.)
                continue
            points = []
            for (p,q,r),(s,t,u) in frames:
                if not all(map(_number,(p,q,r,s,t,u))) or p*t==q*s:
                    raise ValueError("nonsingular finite affine frame required")
                points.append([(p*(a+b)+q*(v+w))/2+r,(s*(a+b)+t*(v+w))/2+u,
                               (abs(p)*(b-a)+abs(q)*(w-v))/2,
                               (abs(s)*(b-a)+abs(t)*(w-v))/2])
            cells[str(len(area))] = points
            area.append(m[0])
    mask = unit["covered"]
    if (not unit["metrics"] or len(mask)!=len(area) or any(type(v)!=bool for v in mask)
            or not cells or not all(_number(a) and a>=0 for a in area)):
        raise ValueError("need finite areas, complete boolean map and metrics")
    ledger = dict(area_mm2=fsum(area),uncovered_mm2=fsum(a for a,m in zip(area,mask) if not m),
                  uncovered_W={},tiles_mm2=area,bins={})
    for name,metric in unit["metrics"].items():
        receiver = plan["plates"][plate]["receivers"][name]
        fm._score([0,0],metric["limits_A"])
        ids = [b["id"] for b in receiver["bins"]]
        if not ids or len(set(ids))!=len(ids):
            raise ValueError("distinct illumination bins required")
        nodal = "nodes_by_bin" in metric
        if nodal:
            profiles = metric["nodes_by_bin"]
            if "density_by_bin" in metric or "density" in metric or set(profiles)!=set(ids):
                raise ValueError("one vertex profile per bin required")
        elif "density_by_bin" in metric:
            profiles = metric["density_by_bin"]
            if "density" in metric or set(profiles)!=set(ids):
                raise ValueError("one spatial profile per bin required")
        else:
            profiles = dict.fromkeys(ids,metric["density"])
        records = ledger["bins"][name] = {}
        for row in receiver["bins"]:
            p = row["incident_W"]
            l,h = row["responsivity_A_W"]
            if not all(map(_number,(p,l,h))) or p<=0 or not 0<=l<=h:
                raise ValueError("invalid passive receiver")
            profile = profiles[row["id"]]
            if nodal:
                weights = film_profile.integrate(profile,len(x),len(y),moments)
            elif len(profile)!=len(area) or any(not _number(d) or d<0 for d in profile):
                raise ValueError("nonnegative relative irradiance per tile required")
            else:
                weights = [d*a for d,a in zip(profile,area)]
            total = fsum(weights)
            if not _number(total) or total<=0:
                raise ValueError("zero or invalid integrated illumination")
            fractions = [w/total for w in weights]
            records[row["id"]] = dict(fractions=fractions,incident_W=p,
                uncovered_W=p*fsum(f for f,m in zip(fractions,mask) if not m))
        ledger["uncovered_W"][name] = fsum(r["uncovered_W"] for r in records.values())
    for key,rule in unit.get("joint",{}).items():
        coeff = rule["coefficients"]
        if (not key.strip() or key in unit["metrics"] or not coeff
                or not coeff.keys()<=unit["metrics"].keys()
                or not all(map(_number,coeff.values())) or not any(coeff.values())):
            raise ValueError("supply a named linear combination of registered currents")
        fm._score([0,0],rule["limits_A"])
    for key,rule in unit.get("ratios",{}).items():
        currents = unit["metrics"].keys() | unit.get("joint",{}).keys()
        if (not key.strip() or key in currents or rule["numerator"] not in currents
                or rule["denominator"] not in currents):
            raise ValueError("name a ratio and two registered currents")
        fm._score([0,0],rule["limits"])
    return cells,area,ledger


def ratio(values,rule):
    a,b = values[rule["numerator"]]
    c,d = values[rule["denominator"]]
    if c<=0:
        return dict(status="unresolved",prediction=None,reason="nonpositive_denominator_possible")
    extrema = [x/y for x in (a,b) for y in (c,d)]
    return fm._score([min(extrema),max(extrema)],rule["limits"])


def evaluate(unit,plan,registration,maps):
    _,area,ledger = registration
    plate = unit["plate"]
    rules = {**unit["metrics"],**unit.get("joint",{})}
    samples = []
    states = []
    for ds,errors in maps:
        values = {}
        for name in unit["metrics"]:
            receiver = plan["plates"][plate]["receivers"][name]
            fractions = ledger["bins"][name]
            terms = []
            for i,mapped in enumerate(unit["covered"]):
                weights = [fractions[b["id"]]["fractions"][i] for b in receiver["bins"]]
                if not any(weights):
                    continue
                if mapped:
                    site = str(i)
                    stack = fm._stack(plan,plate,ds[plate][site])
                    # A single readout with rescaled incident powers preserves
                    # shared layer errors across bins and subdivision.
                    bins = [dict(b,incident_W=b["incident_W"]*w)
                            for b,w in zip(receiver["bins"],weights) if w]
                    terms.append(fm.readout(stack,layer_errors_nm=errors[plate][site],
                                            **dict(receiver,bins=bins))["current_A"])
                else:
                    terms.append([0.,fsum(w*b["incident_W"]*b["responsivity_A_W"][1]
                                         for w,b in zip(weights,receiver["bins"]))])
            values[name] = [fsum(row[j] for row in terms) for j in (0,1)]
        for name,rule in unit.get("joint",{}).items():
            values[name] = [fsum(c*values[k][j if c>=0 else 1-j]
                                 for k,c in rule["coefficients"].items()) for j in (0,1)]
        samples.append(values)
        flags = {fm._score(values[k],r["limits_A"])["status"] for k,r in rules.items()}
        flags.update(ratio(values,r)["status"] for r in unit.get("ratios",{}).values())
        states.append("fail" if "fail" in flags else "pass" if flags=={"pass"} else "unresolved")
    metrics = {k:fm._score([min(s[k][0] for s in samples),max(s[k][1] for s in samples)],
                           r["limits_A"]) for k,r in rules.items()}
    ratios = {}
    for name,rule in unit.get("ratios",{}).items():
        rows = [ratio(v,rule) for v in samples]
        bad = next((s for s in rows if s["prediction"] is None),None)
        ratios[name] = bad or fm._score([min(s["prediction"][0] for s in rows),
                                       max(s["prediction"][1] for s in rows)],rule["limits"])
    return dict(metrics=metrics,ratios=ratios,coverage=ledger,subcell_status=states,
                status=states[0] if len(set(states))==1 else "unresolved")


def portfolio(conflicts,boxes,quotes,budget,horizon):
    """Exact maximum weighted union over affordable subsets within the horizon."""
    keys = sorted(k for k,(_,q) in quotes.items() if q["cost"]<=budget)
    masks = {}
    for k in keys:
        d = quotes[k][1]["halfwidth"]
        w = [b["probes"][k] for b in boxes]
        masks[k] = {i for i,(a,b,_) in enumerate(conflicts)
                    if w[a][1]+d<w[b][0]-d or w[b][1]+d<w[a][0]-d}
    def score(indices):
        return fsum(conflicts[i][2] for i in indices)
    scores = {k:score(masks[k]) for k in keys}
    best = (0.,0,0,())
    for size in range(1,min(horizon,len(keys))+1):
        for subset in combinations(keys,size):
            cost = sum(quotes[k][1]["cost"] for k in subset)
            if cost<=budget:
                value = score(set().union(*(masks[k] for k in subset)))
                best = min(best,(-value,cost,size,subset))
    order = sorted(best[3],key=lambda k:(-scores[k],quotes[k][1]["cost"],k))
    return dict(scores=scores,selected=order[0] if order else None,portfolio=order,
                cost=best[1],separated_weight=-best[0],remaining=budget,
                conflict_weight=score(range(len(conflicts))))


def example(plan):
    from .film_yield import example as single
    args = single(plan)
    for u in args["units"]:
        del u["spot"],u["receiver"],u["limits_A"]
        front = [[1,0,15],[0,1,5]]
        u.update(x_mm=[-.16,0,.16],y_mm=[-.16,0,.16],
                 frames=[front,front,[[-1,0,-15],[0,1,5]]],
                 covered=[True,True,True,True],
                 metrics=dict(signal=dict(density=[2,1,2,1],limits_A=[.000454,.0005]),
                              pump=dict(density=[1,2,1,2],limits_A=[.00015,.000223])))
    offset = [[1,0,13],[0,1,5]]
    args["units"].append(dict(args["units"][0],id="C",frames=[offset,offset,[[-1,0,-13],[0,1,5]]],
                              covered=[True,False,False,False]))
    args.update(horizon=2)
    return args


def contour(job):
    """Extend the shared design before selection, keeping holdouts separate."""
    design,solve = job["steps"]
    receivers = design["arguments"]["products"]["part"]["receivers"]
    bins = receivers["signal"]["bins"]
    bins[0]["incident_W"] = .0007
    bins.append(dict(bins[0],id="red",incident_W=.0003,range_nm=[604.99,605.01],
                     angle_deg=44,angle_range_deg=[43.99,44.01]))
    args = solve["arguments"]
    args["conditional"] = True
    for u in args["units"]:
        u["contour_mm"] = [[[-.16,-.16],[.16,-.16],[.16,0],[0,.16],[-.16,.16]],
                           [[-.12,-.12],[-.04,-.12],[-.04,-.04],[-.12,-.04]]]
        u["metrics"]["signal"] = dict(density_by_bin=dict(signal=[2,1,2,1],red=[1,3,1,3]),
                                      limits_A=[.00045,.0005])
        u["joint"] = dict(balance=dict(coefficients=dict(signal=1,pump=-1),limits_A=[.00022,.0004]))
    return job


def wafer(job):
    """Curved, continuously illuminated parts under shared calibration."""
    args = job["steps"][1]["arguments"]
    args.update(reading_cells=12)
    for u in args["units"]:
        del u["contour_mm"]
        u["ellipses_mm"] = [[0,0,.16,.14],[-.06,-.05,.024,.02]]
        u["metrics"] = dict(signal=dict(nodes_by_bin=dict(signal=[4,2,1,3,2,1,1,1,2],
                          red=[1,2,3,1,2,4,1,2,4]),limits_A=[.00045,.0005]),
                          pump=dict(nodes_by_bin=dict(pump=[1,2,3,1,2,3,1,2,3]),
                                    limits_A=[.00015,.000223]))
        u["ratios"] = dict(rejection=dict(numerator="balance",denominator="pump",limits=[1.,2.]))
    return job
