"""Marginals of ordered Poisson exposures conditional on an unordered multiset."""
from fractions import Fraction as F
from flint import arb


def conditional_labels(means, totals, risk, *, max_states=65536, relative_ppm=0):
    """Rows are physical gates and columns are stored records.

    Assume independent Poisson totals with known strictly positive means.
    Repeated counts are exchangeable and kept together. Error control is
    conditional on the unordered multiset under any fixed storage permutation.
    Work grows as n*2**n, with 2**n states per pass.
    """
    n = len(means)
    if (not n or len(totals) != n or any(type(t) is not int or t < 0 for t in totals)
            or not 0 < F(risk) < 1 or any(F(m) <= 0 for m in means)):
        raise ValueError("require aligned positive means, integer totals and a valid risk")
    # Divide all products by the largest product (sorted pairing).
    # Piecewise linear column offsets keep every exponent nonpositive.
    if type(max_states) is not int or max_states < 2 or n >= max_states.bit_length():
        raise ValueError("insufficient subset state budget")
    ranks = sorted(range(n), key=lambda i: F(means[i]))
    ordered = sorted(totals)
    logs = [arb(str(F(m))).log() for m in means]
    column = [arb(0)]
    for j in range(1, n):
        column.append(column[-1]+logs[ranks[j]]*(ordered[j]-ordered[j-1]))
    offsets = dict(zip(ordered, column))
    edges = [None]*n
    for j, i in enumerate(ranks):
        edges[i] = [((t-ordered[j])*logs[i]+column[j]-offsets[t]).exp() for t in totals]
    error = F(relative_ppm)/10**6
    if not 0 <= error < 1:
        raise ValueError("relative mean error must be below one million ppm")
    if error:
        # Subtract one common count center from each exponent. The removed
        # product of row factors cancels even when the true means vary.
        center = (max(totals)+min(totals))//2
        offsets = [(1+arb(str(sign*error))).log() for sign in (-1, 1)]
        scales = [[((t-center)*offsets[side if t >= center else 1-side]).exp()
                   for t in totals] for side in (0, 1)]
        (zlo, lo), (zhi, hi) = [
            _sums([[v*f for v, f in zip(row, scale)] for row in edges]) for scale in scales]
        normalizer = zlo.union(zhi)
        probabilities = [[(x/zhi).union(y/zlo).intersection(arb(".5", ".5"))
                          for x, y in zip(a, b)] for a, b in zip(lo, hi)]
    else:
        normalizer, marginal = _sums(edges)
        probabilities = [[v/normalizer for v in row] for row in marginal]
    cutoff = arb(str(F(risk)/(n*n)))
    possible = []
    for row in probabilities:
        kept = {t for t, probability in zip(totals, row) if not probability < cutoff}
        possible.append([j for j, t in enumerate(totals) if t in kept])
    return dict(normalizer=normalizer, probabilities=probabilities, possible=possible)


def _sums(edges):
    n = len(edges)
    size = 1 << n
    forward = [arb(0)]*size
    backward = [arb(0)]*size
    forward[0] = backward[-1] = arb(1)
    for mask in range(1, size):
        i = bin(mask).count("1")-1
        forward[mask] = sum(forward[mask ^ (1 << j)]*edges[i][j] for j in range(n) if mask & (1 << j))
    marginal = [[arb(0)]*n for _ in range(n)]
    for mask in reversed(range(size-1)):
        i = bin(mask).count("1")
        for j in range(n):
            if not mask & (1 << j):
                rest = edges[i][j]*backward[mask | (1 << j)]
                backward[mask] += rest
                marginal[i][j] += forward[mask]*rest
    normalizer = forward[-1]
    if not normalizer > 0:
        raise ArithmeticError("increase working precision")
    return normalizer, marginal


def assignment_range(values, weights, possible, *, max_states=65536):
    """Range of a physical weighted mean with record-level Arb intervals."""
    return edge_range([dict(enumerate(values)) for _ in values], weights, possible, max_states=max_states)


def edge_range(matrix, weights, possible, *, max_states=65536):
    """Each physical gate can calibrate the same raw record differently."""
    n = len(matrix)
    w = list(map(F, weights))
    if (not n or len(w) != n or min(w) < 0 or not sum(w) or len(possible) != n
            or type(max_states) is not int or n >= max_states.bit_length()
            or any(type(j) is not int or not 0 <= j < n for row in possible for j in row)):
        raise ValueError("require aligned records, nonnegative weights and adequate state budget")
    states = {0: (F(0), F(0))}
    for row, weight, values in zip(possible, w, matrix):
        low = {j: F(str(values[j].lower().fmpq())) for j in row}
        high = {j: F(str(values[j].upper().fmpq())) for j in row}
        updated = {}
        for mask, (a, b) in states.items():
            for j in row:
                if mask & (1 << j):
                    continue
                both = mask | (1 << j)
                lo, hi = a+weight*low[j], b+weight*high[j]
                if both in updated:
                    x, y = updated[both]
                    lo, hi = min(x, lo), max(y, hi)
                updated[both] = lo, hi
        states = updated
    if not states:
        raise ValueError("no perfect matching")
    a, b = states[(1 << n)-1]
    return arb(str(a/sum(w))).union(arb(str(b/sum(w))))


def pair_orders(means, totals, risk, *, relative_ppm=0, max_orders=40320):
    """Retain permutations using only conditional two-gate inversion risks."""
    from itertools import permutations
    from math import factorial

    n = len(means)
    mu = list(map(F, means))
    error = F(relative_ppm)/10**6
    if (n < 2 or type(max_orders) is not int or factorial(n) > max_orders
            or len(totals) != n or min(mu) <= 0 or not 0 < F(risk) < 1 or not 0 <= error < 1
            or any(type(x) is not int or x < 0 for x in totals)):
        raise ValueError("require valid Poisson model and adequate permutation budget")
    per_pair = F(risk)*2/(n*(n-1))
    threshold = arb(str((1-per_pair)/per_pair)).log()
    constraints = []
    for i, a in enumerate(mu):
        for j, b in enumerate(mu):
            ratio = a*(1-error)/(b*(1+error))
            if ratio <= 1:
                continue
            log_ratio = arb(str(ratio)).log()
            # If a received the lower count, compare to the permutation
            # swapping just these two gates. All other factors cancel.
            forbidden = {(x, y) for x in range(n) for y in range(n)
                         if totals[y] > totals[x] and (totals[y]-totals[x])*log_ratio > threshold}
            if forbidden:
                constraints.append((i, j, forbidden))
    return [p for p in permutations(range(n)) if all((p[i], p[j]) not in banned
                                                     for i, j, banned in constraints)]
