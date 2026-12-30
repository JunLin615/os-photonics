"""Power-conversion bounds from a partial M11-normalized Mueller matrix."""
from math import hypot, isfinite, sqrt


def consistency(a,b,c,d,e,f):
    """Lengths in the co and cross sectors plus correction lower bounds."""
    co = hypot(a+b,c+d,e-f)/2
    cross = hypot(a-b,c-d,e+f)/2
    excess = max(0.,co+cross-1)
    return co,cross,excess,excess/sqrt(6)


def conversion(elements, *, source, radius=None):
    """Bound crossed power / total return under an absolute six-vector L2 budget."""
    if not isinstance(source,str) or not source.strip():
        raise ValueError("supply data and error provenance")
    if (len(elements)!=6 or
            any(type(x) not in (int,float) or not isfinite(x) or abs(x)>10 for x in elements)):
        raise ValueError("expected six finite normalized entries in [-10,10]")
    co,cross,excess,_ = consistency(*elements)
    # At given fraction x each three-vector is constrained to a ball.
    def distance(x):
        return sqrt(2)*hypot(max(0.,co-(1-x)),max(0.,cross-x))

    center = min(1.,max(0.,(1+cross-co)/2))
    minimum = distance(center) if excess else 0.
    # With a single deterministic Jones map the two radii are
    # prescribed lengths rather than upper bounds. The same center
    # minimizes the resulting quadratic on [0,1].
    def pure_distance(x):
        return sqrt(2)*hypot(co-(1-x),cross-x)

    result = dict(source=source,minimum_l2=minimum,radius=radius,
                  thresholds_l2=dict(mixture=minimum,single=pure_distance(center),
                                     diagonal_mixture=distance(0.),
                                     diagonal_single=pure_distance(0.)))
    if radius is None:
        return dict(result,status="unknown_error")
    if type(radius) not in (int,float) or not isfinite(radius) or radius<0:
        raise ValueError("expected a nonnegative absolute L2 bound")
    if radius<minimum-1e-13:
        return dict(result,status="incompatible")
    def compatible(low,high):
        # Any completion can be averaged with its conjugation by
        # diag(1,-1) on both sides, cancelling the missing blocks.
        x = min(high,max(low,.5))
        product = x*(1-x)
        pad = radius/sqrt(2)
        limit = 2*sqrt(product+min(product,(co+pad)*(cross+pad)))
        return dict(result,status="compatible",cross_power_fraction=[low,high],
                    cross_block_norm=[0.,limit],
                    cross_block_bound="exact_range" if not radius else "outer_range")

    if radius==0:
        if cross>1-co:
            return dict(result,status="unresolved_boundary")
        return compatible(cross,1-co)
    if radius-minimum<=1e-13:
        return dict(result,status="unresolved_boundary")

    def edge(end):
        if distance(end)<=radius:
            return end
        good = center
        for _ in range(60):
            mid = (good+end)/2
            if distance(mid)<=radius:
                good = mid
            else:
                end = mid
        return end
    interval = [edge(0.),edge(1.)]
    return compatible(*interval)


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(conversion(**json.load(sys.stdin)),allow_nan=False))
