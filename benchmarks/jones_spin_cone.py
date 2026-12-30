"""Project the shared-baseline family with rational spin inequalities. #1110 comment 8236259499."""
from fractions import Fraction as F
import json
import sys
import numpy as np
from jones_gain import setup, SHIFT
from os_photonics.jones_probe import _functional


def project(rows, objective):
    """Range of A + B x + C y over a+b x+c y >= 0. None denotes infinity."""
    A, B, C = objective
    if not B and not C:
        return A, A
    if not C:
        return project([(a, c, b) for a, b, c in rows], (A, C, B))
    lower, upper, direct = [], [], []
    for a, b, c in rows:
        # Substitute y = (z-A-Bx)/C and eliminate x.
        d, e, f = a-c*A/C, b-c*B/C, c/C
        if not e:
            direct.append((d, f))
        elif e > 0:
            lower.append((-d/e, -f/e))
        else:
            upper.append((-d/e, -f/e))
    direct.extend((a-u, b-v) for a, b in upper for u, v in lower)
    if any(not b and a < 0 for a, b in direct):
        raise ValueError("inconsistent family")
    lo = max((-a/b for a, b in direct if b > 0), default=None)
    hi = min((-a/b for a, b in direct if b < 0), default=None)
    if lo is not None and hi is not None and lo > hi:
        raise ValueError("empty projection")
    return lo, hi


def signal(row, key, v):
    y = list(map(F, row["responses"][key]["signal"]))
    w = _functional(v)
    gain = list(map(F, row["gains"]))
    return np.array([sum(w[i]*t for i, t in enumerate(y)),
                     w[0]*y[0], y[0]*sum(w[i]/gain[i] for i in range(1, 16))], dtype=object)/2


def constraints(row, wavelength):
    # Each main or pilot gain becomes (g + y/r)/(1+x).
    low, high = F(93, 100), F(107, 100)
    yield F(0), F(1), F(0)
    for ratio, group in ((F(1), row["gains"][:1]), (F(7, 8), row["pilots"])):
        for g in set(map(F, group)):
            yield g-low, -low, 1/ratio
            yield high-g, high, -1/ratio
    yield None
    yield from spin_constraints(wavelength, lambda key, v: signal(row, key, v),
                                np.array([F(1), F(0), F(0)]))


def spin_constraints(wavelength, read, unit):
    # Bound 1/omega. Use nonnegative net and sideband power to
    # weaken the lower bound even when net - 15*other changes sign.
    p = F("3.14159265358979323846")
    small = F(wavelength, 2*299792458*10**9)/(p+F(1, 10**20))
    large = F(wavelength, 2*299792458*10**9)/p
    et, en, eo = map(F, SHIFT[1:])
    for spin in (1, -1):
        for a, b in [(1, 0), (0, 1), (1, 1), (1, -1), (1, 1j), (1, -1j)]:
            v = np.kron([a, b], [1, 1j*spin])
            k = int(abs(a)**2+abs(b)**2)
            torque, net, other = [read(key, v)/k for key in ("torque_Nm", "net_W", "other_W")]
            yield net+en*unit
            yield other+eo*unit
            yield large*(net+en*unit+15*(other+eo*unit))+et*unit-spin*torque
            yield spin*torque+et*unit-small*(net-en*unit)+15*large*(other+eo*unit)


def trial(row, wavelength, held):
    rows = []
    pending = list(constraints(row, wavelength))
    for method in ("gains", "spin"):
        for item in pending:
            if item is None:
                break
            rows.append(item)
        if method == "gains":
            pending = pending[len(rows)+1:]
        assert all(a >= 0 for a, _, _ in rows)  # nominal point retained
        x = project(rows, (F(0), F(1), F(0)))
        for i, v in enumerate(held):
            objective = signal(row, "axial_N", v)
            lo, hi = project(rows, objective)
            sign = int(lo is not None and lo > SHIFT[0])-int(hi is not None and hi < -SHIFT[0])
            yield dict(radius_nm=row["radius_nm"], fixed=row["fixed"], scale=row["scale"],
                       method=method, state=i, sign=sign, baseline_N=str(objective[0]),
                       interval_N=[str(lo) if lo is not None else None, str(hi) if hi is not None else None],
                       max_growth=str(x[1]) if x[1] is not None else None)


if __name__ == "__main__":
    cache = {}
    for line in sys.stdin:
        row = json.loads(line)
        if row["factor"] == 1:
            r = row["radius_nm"]
            w = {142.08: 532, 161: 488}[r]
            if r not in cache:
                cache[r] = setup(r, w)[1]
            for result in trial(row, w, cache[r]):
                print(json.dumps(result, allow_nan=False))
