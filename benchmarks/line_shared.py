"""Search opposing spectra with a common photon scale. #1110 comment 8233572058."""
from fractions import Fraction
from math import log
from pathlib import Path
import json
import sys
import numpy as np
from scipy.optimize import linprog
from flint import arb, ctx
from os_photonics.count_limits import _mean_interval
from os_photonics.split_exposure import fit
from os_photonics.line_monitor import prepare
from os_photonics.line_witness import certify

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_witness import grid


def constraints(channels, alpha, t, n):
    # Variables: atom masses, three actual red fractions and n/N.
    A, rhs = [], []
    profiles = ((1+t)/2, t*t, (1+t**3)/2)
    threshold = log(24/alpha)
    for j, (arm, profile) in enumerate(zip(channels, profiles)):
        unit = np.zeros(len(t)+4)
        unit[len(t)+j] = 1
        residual = unit.copy()
        residual[:len(t)] = -profile
        for sign in (1, -1):
            A.append(sign*residual)
            rhs.append(arm["split_error"])
        error = arm["efficiency_error"]
        for k, (light, dark, gains) in enumerate(zip(arm["counts"], arm["dark_counts"],
                                                    (arm["red_gain"], [1, 1]))):
            a, b = _mean_interval(light, threshold)
            c, d = _mean_interval(dark, threshold)
            lo = max(0., a-d/arm["dark_duration_ratio"])/(n*gains[1]*(1+error))
            hi = (b-c/arm["dark_duration_ratio"])/(n*gains[0]*(1-error))
            # lo*(n/N) <= k + (1-2k)*red <= hi*(n/N)
            for sign, scale in ((1, hi), (-1, lo)):
                constraint = sign*(1-2*k)*unit
                constraint[-1] = -sign*scale
                A.append(constraint)
                rhs.append(-sign*k-1e-8)
    return np.array(A), np.array(rhs)


def compare(stream, bases=None, doses=None):
    atoms = grid()
    t = np.array(list(map(float, atoms)))
    nodes, weights = np.polynomial.legendre.leggauss(16)
    centers = (3*t[:, None]+nodes)/4
    bases = {} if bases is None else bases
    objectives = {}
    if doses is None:
        doses = (("unknown", None), ("exact", 0), ("001", 1000), ("01", 10000))
    for row in map(json.loads, stream):
        if row["witness_status"] == "already_resolved":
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
        n = row["n"]
        frame = row["frame"]
        channels = [frame[k] for k in ("linear", "quadratic", "cubic")]
        A, rhs = constraints(channels, frame["alpha"], t, n)
        for mode, delta in doses:
            nominal = None if delta is None else [n-delta, n+delta]
            bounds = (0, None) if delta is None else (n/(n+delta), n/(n-delta))
            trials = []
            for f, sign in zip(objectives[key, bias], row["target_signs"]):
                sol = linprog(np.r_[sign*f/max(abs(f)), np.zeros(4)], A_ub=A, b_ub=rhs,
                              A_eq=np.r_[np.ones(len(t)), np.zeros(4)][None, :], b_eq=[1],
                              bounds=[(0, 1)]*(len(t)+3)+[bounds],
                              options=dict(primal_feasibility_tolerance=1e-10))
                if not sol.success:
                    trials.append(dict(status="solver", message=sol.message))
                    continue
                loc = np.flatnonzero(sol.x[:len(t)] > 0)
                positions = [str(atoms[i]) for i in loc]
                masses = [str(float(sol.x[i])) for i in loc]
                p = list(map(Fraction, masses))
                m, v, w = [sum(u*atoms[i]**j for u, i in zip(p, loc))/sum(p) for j in (1, 2, 3)]
                exposure = fit(channels=channels, red_fractions=[(1+m)/2, v, (1+w)/2],
                               alpha=frame["alpha"], nominal_range=nominal)
                check = certify(basis=basis, limits=row["result"]["limits"], positions=positions,
                                masses=masses, mixing=".25", bias=bias)
                valid = check["status"] == "inside" and exposure["status"] == "compatible"
                reversal = valid and any(value*s < -arb("1e-28")
                                         for value, s in zip(check["force_N"], row["target_signs"]))
                trials.append(dict(check, positions=positions, masses=masses, exposure=exposure,
                                   verified=valid, reversal=reversal))
            yield dict(row, mode=mode, shared=trials, reversal=any(x.get("reversal") for x in trials))


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in compare(sys.stdin):
            print(json.dumps(row, default=lambda x: x.str(more=True)), flush=True)
