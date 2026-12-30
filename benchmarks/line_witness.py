"""Seek sign reversals inside a moment box. #1110 comment 8233456905."""
import json
import sys
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
from flint import arb, ctx
from os_photonics.line_monitor import prepare
from os_photonics.line_witness import certify


def grid():
    points = [Fraction(i, 100) for i in range(-100, 101)]
    m, v = Fraction(-4, 1000), Fraction(23696, 100000)
    for s in (-1, 1):
        points.extend((Fraction(s, 1000), (m-s*v)/(1-s*m)))
    return points


def compare(stream):
    atoms = grid()
    t = np.array(list(map(float, atoms)))
    powers = t[None, :]**np.arange(1, 4)[:, None]
    nodes, weights = np.polynomial.legendre.leggauss(16)
    centers = (3*t[:, None]+nodes)/4
    bases, objectives = {}, {}
    for row in map(json.loads, stream):
        if row["mode"] != "dual" or row["n"] != 10**6:
            continue
        if row["result"]["status"] != "unresolved":
            yield dict(row, witness_status="already_resolved")
            continue
        key = row["pair"], row["dispersion"]
        if key not in bases:
            bases[key] = prepare(**row["setup"])
        basis = bases[key]
        bias = row["bias"]
        if (key, bias) not in objectives:
            density = 1+3*float(bias)*np.sign(t[:, None])*nodes
            objectives[key, bias] = [
                (density*np.polynomial.chebyshev.chebval(centers, list(map(float, b["coefficients_N"]))))
                @weights/2 for b in basis]
        limits = row["result"]["limits"]
        lo, hi = np.array([limits[k] for k in ("normalized_mean", "second", "third")]).T
        trials = []
        for f, sign in zip(objectives[key, bias], row["target_signs"]):
            fit = linprog(sign*f/max(abs(f)), A_ub=np.vstack((powers, -powers)),
                          b_ub=np.r_[hi, -lo]-1e-8, A_eq=np.ones((1, len(t))), b_eq=[1],
                          options=dict(primal_feasibility_tolerance=1e-10))
            if not fit.success:
                trials.append(dict(status="solver", message=fit.message))
                continue
            loc = np.flatnonzero(fit.x > 0)
            positions = [str(atoms[i]) for i in loc]
            masses = [str(float(fit.x[i])) for i in loc]
            result = certify(basis=basis, limits=limits, positions=positions, masses=masses,
                             mixing=".25", bias=bias)
            if "force_N" in result:
                result["reversed"] = any(v*s < -arb("1e-28")
                                         for v, s in zip(result["force_N"], row["target_signs"]))
            trials.append(dict(result, positions=positions, masses=masses))
        found = any(r.get("reversed") for r in trials)
        yield dict(row, trials=trials, witness_status="reversal" if found else "not_found")


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in compare(sys.stdin):
            print(json.dumps(row, default=lambda x: x.str(more=True)), flush=True)
