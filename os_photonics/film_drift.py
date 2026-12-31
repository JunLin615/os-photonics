"""Continuous deposition paths and time-correlated optical gain."""
from .finite_aperture import _number


def controls(fields, interval):
    """de Casteljau restriction of a vector Bernstein polynomial."""
    if len(fields)<2 or any(f.keys()!=fields[0].keys() for f in fields):
        raise ValueError("need corresponding material controls")
    if any(len(v)!=4 or not all(map(_number,v)) for f in fields for v in f.values()):
        raise ValueError("need four finite map coefficients per control")

    def split(rows,t):
        left,right = [],[]
        while rows:
            left.append(rows[0])
            right.append(rows[-1])
            rows = [{m:[(1-t)*x+t*y for x,y in zip(f[m],g[m])] for m in f}
                    for f,g in zip(rows,rows[1:])]
        return left,right[::-1]

    a,b = interval
    if not 0<=a<=b<=1:
        raise ValueError("invalid process interval")
    left,_ = split(fields,b)
    return split(left,a/b if b else 0)[1]


def project(state,row):
    if not isinstance(state,dict):
        return state
    if "meters" in state:
        from .film_surface import project as evaluate
        return evaluate(state,row)
    from .film_tensor_map import blend
    t = blend(state,row)
    values = [(1-t)*x+t*y for x,y in state["vertices"]]
    return [min(values),max(values)]


def constrain(state,row,limits):
    """Clip the joint endpoint polygon by both sides of the observation strip."""
    if "meters" in state:
        from .film_surface import constrain as clip
        return clip(state,row,limits)
    from .film_tensor_map import blend
    t = blend(state,row)
    points = state["vertices"]
    for bound,sign in zip(limits,(1,-1)):
        clipped = []
        def distance(p):
            return sign*((1-t)*p[0]+t*p[1]-bound)
        for p,q in zip(points,points[1:]+points[:1]):
            d,e = distance(p),distance(q)
            if d>=0:
                clipped.append(p)
            if d*e<0:
                clipped.append([a+(b-a)*d/(d-e) for a,b in zip(p,q)])
        if not clipped:
            return None
        points = clipped
    return dict(state,vertices=points)


def example(job):
    args = job["steps"][1]["arguments"]
    args.pop("rounds")
    args.pop("blind_csv")
    args.update(drift=dict(duration_s=60,end_gain=[.94,1.06]),horizon=2)
    args.update(width_nm=[19.9,20.1],width_cells=1)
    for name,lot in args["lots"].items():
        start,end = lot["fields"]
        mid = {m:[.5*(a+b) for a,b in zip(start[m],end[m])] for m in start}
        for v in mid.values():
            v[3] = .00022
        lot["fields"].insert(1,mid)
        for row in lot["training"]+lot["blind"]:
            if row["channel"] in ("R","T"):
                row["time_s"] = 0 if row["role"]!="blind" else 60
        lot["candidates"] = [dict(id="spectrum"+name,role="witness",plate="witness",
            spot=dict(outer=1.),channel="R",polarization="s",angle_deg=45,
            range_nm=[599.99,600.01],resolve_process=True,halfwidth=.0001,cost=3,time_s=50)]
    args["lots"]["A"]["candidates"].append(dict(args["lots"]["A"]["training"][-1],
        id="standard",halfwidth=.00001,cost=1,time_s=50))
    return job
