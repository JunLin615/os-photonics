"""Two-stage discrimination with a common bounded additive instrument bias."""


def compare(*, predictions, covariance, coefficients, training, shifts, radius, tolerance):
    """Check one design. Readings have training columns first.

    Each row is one candidate without bias. Both hypotheses have
    independent initial factors in [-1,1]. The first may drift by a
    specified amount only on held columns. The held factor after a
    shift is not clipped. Noise balls use the same covariance metric.
    """
    import numpy as np

    p, cov, b, d = [np.asarray(x, float) for x in (predictions, covariance, coefficients, shifts)]
    if (p.ndim != 2 or len(p) < 2 or type(training) is not int or not 0 < training < p.shape[1]
            or cov.shape != (p.shape[1],)*2 or b.shape != (p.shape[1],)
            or d.ndim != 1 or not len(d) or np.any(d == 0)
            or not all(np.isfinite(x).all() for x in (p, cov, b, d))
            or not np.array_equal(cov, cov.T) or not 0 <= radius < np.inf
            or not 0 <= tolerance < np.inf):
        raise ValueError("invalid candidate predictions, covariance, factors or budgets")
    root = np.linalg.cholesky(cov)

    def pair(i, j, shift, n):
        diff = p[i, :n]-p[j, :n]
        diff[training:] += shift*b[training:n]
        # The leading block of the Cholesky factor whitens the training
        # marginal without conditioning on future readings.
        z, w = np.linalg.solve(root[:n, :n], np.column_stack((diff, b[:n]))).T
        norm = w@w
        if not np.isfinite(norm) or (not norm and np.any(b[:n])):
            raise ArithmeticError("unresolved bias norm")
        factor = float(np.clip(-(z@w)/norm, -2, 2)/2) if norm else 0.
        first, second = p[i, :n]+factor*b[:n], p[j, :n]-factor*b[:n]
        first[training:] += shift*b[training:n]
        distance = float(np.linalg.norm(z+2*factor*w))
        midpoint = first/2+second/2
        if not np.isfinite(distance) or not np.isfinite(midpoint).all():
            raise ArithmeticError("unresolved distance")
        return dict(pair=[i, j], shift=float(shift), factors=[factor, -factor],
                    distance=distance, midpoint=midpoint.tolist())

    def assess(rows):
        closest = min(rows, key=lambda r: r["distance"])
        margin = closest["distance"]-2*radius
        status = "separated" if margin > tolerance else "overlap" if margin < -tolerance else "unresolved"
        return dict(status=status, margin=margin, closest=closest, rows=rows)

    films = assess([pair(i, j, 0., training) for i in range(len(p)) for j in range(i)])
    drift = assess([pair(i, j, s, len(b)) for s in d for i in range(len(p)) for j in range(len(p))])
    return dict(training=films, drift=drift,
                score=min(films["closest"]["distance"], drift["closest"]["distance"]))


if __name__ == "__main__":
    import json
    import sys

    print(json.dumps(compare(**json.load(sys.stdin)), allow_nan=False))
