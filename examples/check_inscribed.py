"""Independent column replay of heat_inscribed JSONL with only NumPy."""
import json
import sys
import numpy as np

L = 4*142.08e-9
MODES = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0], [2, 0, 0], [0, 0, 2],
         [0, 0, 3], [0, 2, 1], [2, 0, 1], [2, 2, 0], [1, 2, 1], [2, 1, 1]]


def columns(row):
    data = row["target"]
    xyz = np.array(data["centers_m"])/L+.5
    d = np.zeros_like(xyz) if data["widths_m"] is None else np.array(data["widths_m"])/L
    if row["kind"] == "interior":
        if np.any(d <= 0) or np.any(np.linalg.norm(np.abs(xyz-.5)+d/2, axis=1) > .25):
            raise ValueError("cube outside sphere")
    # Tensor quadrature factored into one integral per axis.
    x, w = np.polynomial.legendre.leggauss(12)
    q = np.pi*(np.array(MODES)+[0, 0, .5])
    basis = np.ones((len(q), len(xyz)))
    for j, fn in enumerate((np.cos, np.cos, np.sin)):
        y = xyz[:, j, None]+d[:, j, None]*x/2
        basis *= fn(q[:, j, None, None]*y)@(w/2)
    train = np.vstack([np.ones(len(xyz)), xyz.T, basis[:6]])
    waves = basis[6:]/np.sum(q[6:]**2, axis=1)[:, None]

    def layer(a, b):
        # Integral of joint survival of receiver and source depths.
        lo, hi = xyz[:, 2]-d[:, 2]/2, xyz[:, 2]+d[:, 2]/2
        edges = np.sort(np.stack([np.zeros_like(lo), lo, hi, lo*0+a, lo*0+b]), axis=0)
        mid, half = (edges[1:]+edges[:-1])/2, np.diff(edges, axis=0)/2

        def product(t):
            src = np.divide(hi-t, hi-lo, out=(t < hi).astype(float), where=hi > lo)
            return np.clip(src, 0, 1)*np.clip((b-t)/(b-a), 0, 1)

        return np.sum(half*(product(mid-half/np.sqrt(3))+product(mid+half/np.sqrt(3))), axis=0)

    return train, np.vstack([layer(.30, .44)-layer(.56, .70), waves])/L


def check(row):
    if row["status"] != "matched":
        return dict(status=row["status"])
    train, obs = columns(row)
    ref = np.array(row["reference_K"])
    valid = np.array(row["valid"])
    base = np.array(row["target"]["deposited_W"])
    total = row["total_W"]

    def replay(item, limit):
        p = np.array(item["power_W"])
        if (not np.all(p >= 0) or not np.max(abs(train@(p/total)-row["training"])) <= 1e-9
                or not np.sum(abs(p-base))/total <= limit+1e-9):
            raise ValueError("witness violates training or movement")
        values = obs@p
        np.testing.assert_allclose(item["values_K"], values, atol=1e-19, rtol=1e-10)
        np.testing.assert_array_equal(item["passed"], valid & (abs(values-ref) <= .01*abs(ref)))
        return values

    replay(row["base"], row["relative_l1"])
    result = {}
    for key, extra in (("tied", 0.), ("near", 1e-7), ("free", np.inf)):
        states = []
        for j, pair in enumerate(row[key]):
            values = [replay(item, row["relative_l1"]+extra)[j] for item in pair if "power_W" in item]
            if len(values) < 2 or not valid[j]:
                states.append(None)
                continue
            passed = [abs(v-ref[j]) <= .01*abs(ref[j]) for v in values]
            states.append(dict(mixed=any(passed) and not all(passed),
                               opposite=bool(min(values) < -1e-12 and max(values) > 1e-12)))
        result[key] = states
    return result


if __name__ == "__main__":
    for record in map(json.loads, sys.stdin):
        print(json.dumps(dict(n=record["n"], kind=record["kind"], **check(record))))
