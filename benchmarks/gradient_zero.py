"""Signed force near a radial surrogate zero. #1110 comment 8232285654."""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
import json

import numpy as np
from flint import arb, ctx
from os_photonics.pupil_gauge import _bernstein
from os_photonics.radial_forecast import predict
from os_photonics.radial_enclosure import enclose


def polynomial(coefficients):
    # Exact polynomial in x=10d for the exported binary64 coefficients.
    out = [F(0)]*len(coefficients)
    a, b = [F(1)], [F(0), F(1)]
    for c in coefficients:
        for j, v in enumerate(a):
            out[j] += F(c)*v
        nxt = [F(0)]+[2*v for v in b]
        for j, v in enumerate(a):
            nxt[j] -= v
        a, b = b, nxt
    return out


def roots(model):
    c = [row[0] for row in model["coefficients"]]
    poly = polynomial(c)
    derivative = [j*v for j, v in enumerate(poly)][1:]
    controls = list(_bernstein(derivative, 8))
    monotone = min(controls) > 0 or max(controls) < 0
    left = sum(v*(-1)**j for j, v in enumerate(poly))
    right = sum(poly)
    candidates = [float(z.real)/10 for z in np.polynomial.chebyshev.chebroots(c)
                  if abs(z.imag) < 1e-12 and abs(z.real) <= 1]
    return dict(candidates=candidates, monotone=monotone,
                unique=monotone and left*right <= 0, endpoints=list(map(str, (left, right))))


def reference(r, d):
    core = Decimal("1.5")-d*17/32
    result = enclose(radius_nm=r, wavelength_nm=532, core=(str(core), ".01"),
                     edge=(str(core+d), ".01"), counter=(0, 1), irradiance_W_m2=1000,
                     order=10, steps=20, degree=64, bits=224)
    force, torque = result["force_N"], result["spin_torque_Nm"]
    return [force, torque, torque*2*arb.pi()*299792458000000000/532]


def check(models, r, d):
    truth = reference(r, d)
    levels = [np.polynomial.chebyshev.chebval(float(d*10), np.asarray(m["coefficients"]))
              for m in models]
    limits = ["1e-28", "1e-33", "1e-18"]
    caps = ["3e-22", "1e-32", "3e-17"]
    estimates = []
    for k, (value, floor, cap) in enumerate(zip(truth, limits, caps)):
        low, high = [arb(float(v[k])) for v in levels]
        error = high-value
        resolved = (abs(value) > arb(floor) and abs(high) > arb(floor)
                    and abs(high-low) <= arb(floor))
        passed = (resolved and value*high > 0 and abs(error) <= arb(cap)
                  and 20*abs(error) <= abs(value))
        estimates.append(dict(truth=str(value), prediction=float(high), error=str(error),
                              shift=str(high-low), resolved=resolved, passed=passed))
    sign = 1 if truth[0] > arb("1e-28") else -1 if truth[0] < arb("-1e-28") else 0
    return dict(d=str(d), sign=sign, scores=estimates, joint=all(t["passed"] for t in estimates))


def trial(radius, nodes):
    models = predict(radius_nm=float(radius), wavelength_nm=532, mean_index=[1.5, .01],
                     spin=1, counter=[0, 1], irradiance_W_m2=1000, angles_deg=[90],
                     nodes=nodes, gradients=[0])["models"]
    coarse, fine = map(roots, models)
    comparisons = []
    for root, step in product(fine["candidates"], ("1e-4", "1e-6")):
        center = Decimal(str(root)).quantize(Decimal("1e-12"))
        points = [center+s*Decimal(step) for s in (-1, 1)]
        if max(map(abs, points)) > Decimal(".1"):
            comparisons.append(dict(center=str(center), step=step, status="outside"))
            continue
        records = [check(models, radius, d) for d in points]
        sign = records[0]["sign"]*records[1]["sign"]
        comparisons.append(dict(center=str(center), step=step, records=records,
                                status={1:"same", 0:"weak", -1:"opposite"}[sign]))
    return dict(radius_nm=radius, nodes=nodes, coarse=coarse, fine=fine, comparisons=comparisons)


if __name__ == "__main__":
    with ctx.workprec(224), localcontext() as context:
        context.prec = 60
        for params in product(("142.08", "142.10", "142.12", "142.04", "142.16"), (3, 5, 9)):
            print(json.dumps(trial(*params), allow_nan=False), flush=True)
