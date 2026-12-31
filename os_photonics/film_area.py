"""Registered rectangular products under nonuniform incoherent illumination."""
from itertools import combinations
from math import fsum

from . import film_map as fm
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
    cells = {}
    area = []
    for v,w in zip(y,y[1:]):
        for a,b in zip(x,x[1:]):
            points = []
            for (p,q,r),(s,t,u) in frames:
                if not all(map(_number,(p,q,r,s,t,u))) or p*t==q*s:
                    raise ValueError("nonsingular finite affine frame required")
                points.append([(p*(a+b)+q*(v+w))/2+r,(s*(a+b)+t*(v+w))/2+u,
                               (abs(p)*(b-a)+abs(q)*(w-v))/2,
                               (abs(s)*(b-a)+abs(t)*(w-v))/2])
            cells[str(len(area))] = points
            area.append((b-a)*(w-v))
    mask = unit["covered"]
    if (not unit["metrics"] or len(mask)!=len(area) or any(type(v)!=bool for v in mask)
            or not all(_number(a) and a>0 for a in area)):
        raise ValueError("need finite areas, complete boolean map and metrics")
    ledger = dict(area_mm2=fsum(area),uncovered_mm2=fsum(a for a,m in zip(area,mask) if not m),
                  uncovered_W={})
    for name,metric in unit["metrics"].items():
        receiver = plan["plates"][plate]["receivers"][name]
        fm._score([0,0],metric["limits_A"])
        profile = metric["density"]
        if len(profile)!=len(area) or any(not _number(d) or d<0 for d in profile):
            raise ValueError("nonnegative relative irradiance per tile required")
        weights = [d*a for d,a in zip(profile,area)]
        total = fsum(weights)
        if not _number(total) or total<=0:
            raise ValueError("zero or invalid integrated illumination")
        power = 0.
        for row in receiver["bins"]:
            p = row["incident_W"]
            l,h = row["responsivity_A_W"]
            if not all(map(_number,(p,l,h))) or p<=0 or not 0<=l<=h:
                raise ValueError("invalid passive receiver")
            power += p
        ledger["uncovered_W"][name] = power*fsum(w for w,m in zip(weights,mask) if not m)/total
    return cells,area,ledger


def evaluate(unit,plan,registration,maps):
    _,area,ledger = registration
    plate = unit["plate"]
    metrics = {}
    for name,m in unit["metrics"].items():
        receiver = plan["plates"][plate]["receivers"][name]
        maximum = fsum(b["incident_W"]*b["responsivity_A_W"][1] for b in receiver["bins"])
        weights = [a*d for a,d in zip(area,m["density"])]
        total = fsum(weights)
        samples = []
        for ds,errors in maps:
            terms = []
            for i,(mapped,w) in enumerate(zip(unit["covered"],weights)):
                if w==0:
                    continue
                value = [0.,maximum]
                if mapped:
                    site = str(i)
                    stack = fm._stack(plan,plate,ds[plate][site])
                    value = fm.readout(stack,layer_errors_nm=errors[plate][site],**receiver)["current_A"]
                terms.append((w/total,value))
            samples.append(fm._average(terms))
        metrics[name] = fm._score([min(a for a,b in samples),max(b for a,b in samples)],m["limits_A"])
    states = {m["status"] for m in metrics.values()}
    return dict(metrics=metrics,coverage=ledger,
                status="fail" if "fail" in states else "pass" if states=={"pass"} else "unresolved")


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
