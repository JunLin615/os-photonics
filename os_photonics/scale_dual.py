"""Rational outer bounds for color pairs with one shared scale ratio."""
from fractions import Fraction as F


def system(*, colors, reference_scale, normalizer, scale_gap=0):
    """Return (inequalities with RHS last, objective, upper caps), variables nonnegative."""
    low, high = map(F, reference_scale)
    norm = F(normalizer)
    if not colors or not 0 < low <= high or norm <= 0:
        raise ValueError("need colors, positive ratio bounds and positive normalizer")
    gap = F(scale_gap)
    if gap < 0:
        raise ValueError("negative ratio gap")
    n = 6*len(colors)+1
    rows, cost, caps = [], [], []

    def add(i, values, rhs=0, ratio=0):
        row = [F(0)]*(n+1)
        row[i:i+6] = map(F, values)
        row[-2:] = F(ratio), F(rhs)
        rows.append(row)

    for index, case in enumerate(colors):
        i = 6*index
        a, b = map(F, case["reference_share"])
        g, h = map(F, case["gain"])
        if not 0 < a <= b < 1 or not 0 < g <= h or len(case["samples"]) != 2:
            raise ValueError("need two samples, interior standard and positive gain bounds")
        # Variables x=N0/N, y=N0/(Ng), p1,p2, tq,t(1-q).
        add(i, [1, -h, 0, 0, 0, 0])
        add(i, [-1, g, 0, 0, 0, 0])
        if index and gap:
            # The two scaled reference arms sum to the local ratio.
            add(i, [0,0,0,0,1,1], gap, -1)
            add(i, [0,0,0,0,-1,-1], gap, 1)
            add(i, [0,0,0,0,1,1], high)
            add(i, [0,0,0,0,-1,-1], -low)
            add(i, [0,0,0,0,1-b,-b])
            add(i, [0,0,0,0,a-1,a])
        else:
            add(i, [0, 0, 0, 0, 1, 1], ratio=-1)
            add(i, [0, 0, 0, 0, -1, -1], ratio=1)
            add(i, [0, 0, 0, 0, 1, 0], ratio=-b)
            add(i, [0, 0, 0, 0, -1, 0], ratio=a)
        for j, pair in enumerate([case["reference"], *case["samples"]]):
            (A, B), (C, D) = [[F(v)/norm for v in arm] for arm in pair]
            if not 0 <= A <= B or not 0 <= C <= D:
                raise ValueError("invalid signal box")
            if not j:
                if not A or not C:
                    raise ValueError("positive lower reference signals required")
                caps.extend([high*(1-a)/C, high*b/A, F(1), F(1), high*b, high*(1-a)])
                add(i, [0, A, 0, 0, -1, 0])
                add(i, [0, -B, 0, 0, 1, 0])
                add(i, [C, 0, 0, 0, 0, -1])
                add(i, [-D, 0, 0, 0, 0, 1])
            else:
                l, r = 2-j, j-1
                add(i, [0, A, -l, -r, 0, 0])
                add(i, [0, -B, l, r, 0, 0])
                add(i, [C, 0, l, r, 0, 0], 1)
                add(i, [-D, 0, -l, -r, 0, 0], -1)
        cost.extend([F(0), F(0), F(1, 2), F(1, 2), F(0), F(0)])
    add(0, [0]*6, high, 1)
    add(0, [0]*6, -low, -1)
    return rows, cost+[F(0)], caps+[high]


def certify(model, multipliers, sign):
    """Lower or upper bound the sum of average shares. Supply nonpositive duals."""
    rows, cost, caps = model
    if sign not in (-1, 1) or len(multipliers) != len(rows):
        raise ValueError("need a sign and one proposal per row")
    dual = [min(F(0), F(v)) for v in multipliers]
    combined = [sum(y*x for y, x in zip(dual, col)) for col in zip(*rows)]
    residual = [sign*c-x for c, x in zip(cost, combined)]
    correction = sum(min(F(0), v)*cap for v, cap in zip(residual, caps))
    return sign*(combined[-1]+correction)


def propose(model, sign, digits=None):
    """Optional SciPy heuristic. Zero multipliers are valid on numerical failure."""
    import numpy as np
    from scipy.optimize import linprog
    rows, cost, _ = model
    data = np.array(rows, float)
    out = linprog(sign*np.array(cost, float), data[:, :-1], data[:, -1],
                  options=dict(primal_feasibility_tolerance=1e-10,
                               dual_feasibility_tolerance=1e-10))
    if not out.success or not np.isfinite(out.ineqlin.marginals).all():
        return [0]*len(rows)
    return [float(x) if digits is None else round(float(x), digits) for x in out.ineqlin.marginals]
