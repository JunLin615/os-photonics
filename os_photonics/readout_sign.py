"""Sign certificates for finite source columns and bounded detector tails."""
import numpy as np

from .source_separator import separate


def table(*, training, targets, tolerance, base, limit, transfer_K,
          tails_K, reference, budget_K, signed_projection_K, weak_K):
    """Outer table for nonnegative unit mass with signed projection <= weak_K.

    Columns describe responses at full source power. Reference contains
    nominal fractions. Its sum can differ from one (e.g. numerical replay).
    Budget is the maximum difference per receiver between two physical
    readings. Tails bound coefficient errors on *both* sides. Uses binary64
    data as given and rounds final interval endpoints outwards.
    """
    from fractions import Fraction

    a, b, f, e, r, m, x = [np.asarray(v, float) for v in (
        training, targets, transfer_K, tails_K, reference, signed_projection_K, base)]
    if (r.ndim != 1 or not r.size or x.shape != r.shape or m.shape != r.shape
            or a.ndim != 2 or a.shape[1] != r.size or b.shape != (len(a),)
            or f.ndim != 2 or not len(f) or f.shape[1] != r.size or f.shape != e.shape
            or not all(np.isfinite(v).all() for v in (a, b, f, e, r, m, x))
            or min(r) < 0 or min(x) < 0 or e.min() < 0
            or not all(0 <= v < np.inf for v in (limit, tolerance, budget_K, weak_K))):
        raise ValueError("invalid readout table")

    def q(v):
        return Fraction(float(v))

    def band(mid, delta):
        return [np.nextafter(float(mid-delta), -np.inf), np.nextafter(float(mid+delta), np.inf)]

    bounds = [band(q(v), q(tolerance)) for v in b]
    coeffs = list(map(q, r))
    for row, tail in zip(f, e):
        mid = sum(q(v)*c for v, c in zip(row, coeffs))
        extra = q(max(tail))+sum(q(v)*c for v, c in zip(tail, coeffs))
        bounds.append(band(mid, q(budget_K)+extra))
    bounds.append([min(min(m), weak_K), weak_K])
    return dict(matrix=np.vstack([a, f, m]).tolist(), bands=np.asarray(bounds).tolist(),
                base=x.tolist(), limit=float(limit))


def certify(**kwargs):
    """Return the fixed table and a rationally replayable separator if found."""
    problem = table(**kwargs)
    return dict(table=problem, **separate(**problem))


def replay(*, problem, fractions, rows, reference, tails_K, budget_K, profiles=1):
    """Replay a normalized candidate exactly against the finite table.

    Return signed projection and largest discrepancy with both tails.
    Reject candidates violating the movement, training or readout bands.
    For several profile blocks sum fractions per site before movement.
    Uses the original budget, not the expanded bands used in separation.
    """
    from fractions import Fraction

    def q(v):
        return Fraction(float(v))

    x = list(map(q, fractions))
    if min(x) < 0 or sum(x) == 0:
        raise ValueError("expected nonnegative fractions with positive sum")
    mass = sum(x)
    x = [v/mass for v in x]
    a, b = problem["matrix"], problem["bands"]
    r = list(map(q, reference))
    n = len(x)
    if (type(profiles) is not int or profiles < 1 or len(r) != n
            or len(problem["base"])*profiles != n or len(b) != len(a)
            or not 0 <= rows < len(a)-1 or len(tails_K) != len(a)-rows-1
            or any(len(row) != n for row in a) or any(len(row) != n for row in tails_K)
            or min(r) < 0 or any(min(row) < 0 for row in tails_K)):
        raise ValueError("inconsistent replay data")
    totals = [sum(x[i::n//profiles]) for i in range(n//profiles)]
    if sum(abs(v-q(c)) for v, c in zip(totals, problem["base"])) > q(problem["limit"]):
        raise ValueError("movement exceeded")

    def dot(row, values):
        return sum(q(u)*v for u, v in zip(row, values))

    for row, (lo, hi) in zip(a[:rows], b[:rows]):
        if not q(lo) <= dot(row, x) <= q(hi):
            raise ValueError("training mismatch")
    err = max(abs(dot(row, x)-dot(row, r))+dot(t, x)+dot(t, r)
              for row, t in zip(a[rows:-1], tails_K))
    if err > q(budget_K):
        raise ValueError("readout mismatch")
    return dot(a[-1], x), err
