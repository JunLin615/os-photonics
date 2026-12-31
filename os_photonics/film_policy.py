"""Finite-horizon robust witness selection on an outer cover."""
from functools import lru_cache
from math import fsum


def conditional(conflicts, boxes, quotes, budget, horizon):
    """Minimize worst remaining weighted conflicts after conditional purchases."""
    windows = {}
    for k,(_,q) in quotes.items():
        d = q["halfwidth"]
        windows[k] = [(b["probes"][k][0]-d,b["probes"][k][1]+d) for b in boxes]

    def outcomes(rows,k):
        # Sweep closed intervals. At a tie the incoming and outgoing
        # intervals both contain the endpoint. Open spans are subsets.
        starts,ends = {},{}
        for i in rows:
            a,b = windows[k][i]
            starts.setdefault(a,set()).add(i)
            ends.setdefault(b,set()).add(i)
        active = set()
        fresh = False
        for x in sorted(starts.keys()|ends.keys()):
            if x in starts:
                active.update(starts[x])
                fresh = True
            if x in ends:
                if fresh:
                    yield x,frozenset(active)
                fresh = False
                active.difference_update(ends[x])

    @lru_cache(None)
    def loss(rows):
        return fsum(w for i,j,w in conflicts if i in rows and j in rows)

    @lru_cache(None)
    def search(rows,keys,money,depth):
        current = loss(rows)
        best = (current,current,0,"")
        branches = []
        if current and depth:
            for k in keys:
                cost = quotes[k][1]["cost"]
                if cost>money:
                    continue
                children = []
                for x,subset in outcomes(rows,k):
                    rest = tuple(a for a in keys if a!=k)
                    child = search(subset,rest,money-cost,depth-1)
                    children.append(dict(center=x,retained=len(subset),selected=child["selected"],
                                         residual=child["worst"],immediate=loss(subset)))
                score = (max(c["residual"] for c in children),
                         max(c["immediate"] for c in children),cost,k)
                if score<best:
                    best,branches = score,children
        return dict(selected=best[3] or None,worst=best[0],branches=branches,
                    conflict_weight=current,remaining=money)

    return search(frozenset(range(len(boxes))),tuple(sorted(quotes)),budget,horizon)


def calibrated(conflicts,boxes,quotes,budget,horizon,partitions,fit,schedule=None):
    """Minimax conflict cover with a shared gain updated at each outcome."""
    from .film_yield import _scale
    from .film_drift import project
    if type(partitions)!=int or partitions<1:
        raise ValueError("positive reading subdivision count required")

    def search(state,keys,money,depth,now):
        active = set(state)
        current = fsum(w for i,j,w in conflicts if i in active and j in active)
        best = (current,current,0,"")
        branches = []
        if current and depth:
            for k in keys:
                _,q = quotes[k]
                cost,d = q["cost"],q["halfwidth"]
                if cost>money:
                    continue
                if schedule and (q["time_s"]-q["duration_s"]<now or q["time_s"]>schedule["deadline_s"]):
                    continue
                predictions = {i:boxes[i]["unscaled"][k] for i in state}
                windows = {i:_scale(q,p,state[i]) for i,p in predictions.items()}
                a = min(l for l,h in windows.values())-d
                b = max(h for l,h in windows.values())+d
                # Each closed bin encloses every possible center in that bin.
                # Union their error intervals before conditioning the gain.
                edges = [a]+[a+(b-a)*j/partitions for j in range(1,partitions)]+[b]
                children = []
                rest = tuple(x for x in keys if x!=k and
                    ("booking" not in q or quotes[x][1].get("booking")!=q["booking"]))
                for l,h in zip(edges,edges[1:]):
                    row = dict(q,limits=[l-d,h+d])
                    gains = {i:fit(state[i],p,row) for i,p in predictions.items()}
                    gains = {i:g for i,g in gains.items() if g is not None}
                    if not gains:
                        continue
                    child = search(gains,rest,money-cost,depth-1,q["time_s"] if schedule else None)
                    def diagnostic(g):
                        if q["channel"] in ("R","T"):
                            return project(g,q)
                        if isinstance(g,dict) and ("surface" in g or "meters" in g):
                            return [1,1]
                        return project(g,dict(time_s=q.get("time_s",0)))
                    projected = [diagnostic(g) for g in gains.values()]
                    children.append(dict(center_range=[l,h],retained=len(gains),
                        gain=[min(g[0] for g in projected),max(g[1] for g in projected)],
                        selected=child["selected"],residual=child["worst"],
                        immediate=child["conflict_weight"]))
                score = (max(c["residual"] for c in children),
                         max(c["immediate"] for c in children),cost,k)
                if score<best:
                    best,branches = score,children
        return dict(selected=best[3] or None,worst=best[0],branches=branches,
                    conflict_weight=current,remaining=money)

    result = search({i:b["gain"] for i,b in enumerate(boxes)},tuple(sorted(quotes)),budget,horizon,
                    schedule["start_s"] if schedule else None)
    if schedule:
        result["schedule"] = schedule
        if result["selected"]:
            q = quotes[result["selected"]][1]
            result["slot_s"] = [q["time_s"]-q["duration_s"],q["time_s"]]
    return result
