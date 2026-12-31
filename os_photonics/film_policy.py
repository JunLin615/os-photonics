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
