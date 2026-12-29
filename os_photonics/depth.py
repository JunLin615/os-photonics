"""First moment of nonnegative layer power above an isothermal backing."""
from fractions import Fraction
from math import fsum, isfinite


def depth_bounds(thickness_m, power_W, total_W, scale_range=(1., 1.), *, spans=()):
    """Outer bounds. Layers are listed from illuminated face to backing."""
    def interval(pair):
        lo, hi = pair
        if not (isfinite(lo) and isfinite(hi) and 0 <= lo <= hi):
            raise ValueError("expected ordered nonnegative finite bounds")
        return lo, hi

    lo, hi = interval(total_W)
    thin, thick = interval(scale_range)
    if not thin or not thickness_m or len(thickness_m) != len(power_W):
        raise ValueError("supply one power interval per layer and positive scales")
    if any(not isfinite(t) or t <= 0 for t in thickness_m):
        raise ValueError("expected positive nominal thickness in metres")
    lower, upper = zip(*(interval(pair) for pair in power_W))
    lo, hi = max(lo, fsum(lower)), min(hi, fsum(upper))
    if lo > hi:
        raise ValueError("total inconsistent with layer bounds")

    # Prefix power P[j]-P[i] in [a,b] becomes two directed bounds.
    # Exact binary rationals prevent spurious negative cycles from
    # roundoff in repeated relaxation.
    count = len(lower)
    arcs = []
    if spans:
        def add(i, j, pair):
            if type(i) is not int or type(j) is not int or not 0 <= i < j <= count:
                raise ValueError("expected a nonempty half-open segment range")
            a, b = interval(pair)
            arcs.extend([(i,j,Fraction(b)),(j,i,-Fraction(a))])

        add(0,count,total_W)
        for i, pair in enumerate(power_W):
            add(i,i+1,pair)
        for i,j,pair in spans:
            add(i,j,pair)

    def allocation(high):
        # For the minimum, solve instead for the largest -P.
        graph = arcs if high else [(j,i,w) for i,j,w in arcs]
        dist = [Fraction(0)] + [None]*count
        for _ in range(count+1):
            changed = False
            for i,j,w in graph:
                if dist[i] is not None and (dist[j] is None or dist[i]+w < dist[j]):
                    dist[j] = dist[i]+w
                    changed = True
            if not changed:
                sign = 1 if high else -1
                return [float(sign*(b-a)) for a,b in zip(dist,dist[1:])]
        raise ValueError("inconsistent power spans")

    edges = [0.]
    for t in reversed(thickness_m):
        edges.append(edges[-1]+t)
    edges.reverse()

    def extreme(high):
        # The largest distance from the sink is in layer zero. Put
        # excess power there first to maximize the first moment.
        if arcs:
            p = allocation(high)
            target = fsum(p)
        else:
            target = hi if high else lo
            p = list(lower)
            extra = target-fsum(p)
            for i in (range(len(p)) if high else reversed(range(len(p)))):
                take = min(extra, upper[i]-p[i])
                p[i] += take
                extra -= take
        scale = thick if high else thin
        z = [scale*x for x in (edges[:-1] if high else edges[1:])]
        moment = fsum(x*w for x,w in zip(z,p))
        height = scale*edges[0]
        if not isfinite(moment) or not isfinite(height) or abs(fsum(p)-target)>1e-12*target:
            raise ArithmeticError("unresolved power or depth")
        return dict(power_W=p, total_W=fsum(p), z_m=z, height_m=height, moment_W_m=moment)

    a, b = extreme(False), extreme(True)
    return dict(moment_W_m=[a["moment_W_m"], b["moment_W_m"]], lower=a, upper=b)
