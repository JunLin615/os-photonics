"""Sensitivity of fixed sign certificates to clock drift. #7 8231907593."""
from fractions import Fraction
import json
import sys
import numpy as np
from heat_wings import boxes, entries, L, MODES
from heat_cooling import DELAYS
from os_photonics.cooling_receiver import response
from os_photonics.readout_sign import certify
from os_photonics.source_minimum import minimize

RADII = (1e-7, 1e-6, 1e-5, 1e-4, 1e-3)


def q(v):
    return Fraction(float(v))


def linear(train, bounds, base, limit, weights, slopes):
    # Round a weighted row to binary64 for the LP. Charge the worst
    # coefficient rounding loss to either side using unit mass.
    row = [sum(q(w)*q(v) for w, v in zip(weights, col)) for col in slopes.T]
    loss = max(abs(q(v)-v) for v in row)
    costs = []
    for sign in (1., -1.):
        problem = dict(matrix=np.vstack((train, sign*np.array(row, float))),
                       bands=np.vstack((bounds, [0., 0.])), base=base, limit=limit)
        fit = minimize(**problem)
        if "lower" not in fit:
            return max(map(abs, row))
        costs.append(-Fraction(fit["lower"])+loss)
    return max(costs)


def cases(record):
    total = record["total_W"]
    for train, mode, j, pair in entries(record):
        src, regions = boxes(record["target"], j == 6)
        args = dict(length_m=L, conductivity_W_mK=1., capacity_J_m3K=1e6,
                    sources_m=src, receivers_m=regions[:4])

        def kernel(t, order, radius=0.):
            return response(**args, time_s=t*1e6*L*L, order=order, clock_radius=radius)

        data = [kernel(t, 32, max(RADII)) for t in DELAYS]

        def join(key):
            return total*np.vstack([r[key] for r in data])

        a, e = join("response_K_W"), join("tail_K_W")
        slope, second, tail = [join("clock_"+k+"_K_W") for k in ("slope", "quadratic", "tail")]
        overrun = -np.inf
        for radius in RADII:
            for shift in (-radius, radius):
                direct = np.vstack([kernel(t*(1+shift), 40)["response_K_W"] for t in DELAYS])*total
                overrun = max(overrun, np.max(abs(direct-a-shift*slope)-shift**2*second-tail))
        assert overrun <= 1e-18
        for k, center in enumerate(pair):
            cert = certify(training=train[1:], targets=record["training"][1:], tolerance=1e-9,
                           base=np.array(record["target"]["deposited_W"])/total,
                           limit=np.nextafter(record["relative_l1"]+1e-9, np.inf),
                           transfer_K=a, tails_K=e, reference=center/total, budget_K=1e-12,
                           signed_projection_K=np.sign(mode@center)*mode*total, weak_K=1e-12)
            assert cert["status"] == "excluded"
            n = len(train)-1
            tab = cert["table"]
            weights = np.array(cert["weights"][n:-1])

            def cost(s):
                return linear(train[1:], tab["bands"][:n], tab["base"], tab["limit"],
                              weights[s], slope[s])

            common = cost(slice(None))
            separate = sum(cost(slice(i, i+4)) for i in (0, 4, 8))
            trials = []
            for radius in RADII:
                # Leave the nominal tails charged and pay the entire
                # shifted candidate tail again.
                residual = sum(abs(q(w))*(q(radius)**2*q(max(b))+q(max(t)))
                               for w, b, t in zip(weights, second, tail))
                gap = Fraction(cert["gap"])-residual
                trials.append(dict(radius=radius, residual=float(residual),
                                   common=gap > q(radius)*common,
                                   separate=gap > q(radius)*separate))
            yield dict(pair=record["pair"], weights=record["weights"], axis=record["axis"],
                       n=record["n"], mode=MODES[j+5], endpoint=k, overrun_K=overrun,
                       nominal_gap=cert["gap"], common_cost=str(common), separate_cost=str(separate),
                       trials=trials)


if __name__ == "__main__":
    for row in map(json.loads, sys.stdin):
        for result in cases(row):
            print(json.dumps(result, allow_nan=False))
