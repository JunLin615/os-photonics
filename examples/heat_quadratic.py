"""Quadratic gate and delay control surface. #7 registration 8232129445."""
from itertools import product
import json
import sys
import numpy as np
from heat_trigger import (WIDTH, SIGNS, boxes, entries, L, MODES, DELAYS, response, q,
                          table, separate)

U, V = 1e-4, 2e-4


def controls(s, t):
    return (s, t, 2*s*s-1, s*t, 2*t*t-1)


def hull(a, coefficients):
    points = list(product((-1, 0, 1), repeat=2))
    vertices = np.zeros((9, *a.shape))
    losses = np.zeros(len(a))
    for k, point in enumerate(points):
        weights = controls(*point)
        for i in range(len(a)):
            for j in range(a.shape[1]):
                exact = q(a[i, j])+sum(w*q(c[i, j]) for w, c in zip(weights, coefficients))
                vertices[k, i, j] = float(exact)
                losses[i] = max(losses[i], float(abs(q(vertices[k, i, j])-exact)))
    return vertices, np.nextafter(losses, np.inf)


def cases(record, offset=0., adjust=0., u=U, v=V):
    for train, mode, j, pair in entries(record):
        src, regions = boxes(record["target"], j == 6)
        total = record["total_W"]
        units = 1e6*L**2

        def matrices(offset, duration, order=32, radius=.001):
            data = [response(length_m=L, conductivity_W_mK=1., capacity_J_m3K=1e6,
                             sources_m=src, receivers_m=regions[:4], order=order,
                             time_s=(delay+offset)*units, duration_s=duration*units,
                             clock_radius=radius) for delay in DELAYS]
            return {k: total*np.vstack([r[k] for r in data]) for k in data[0]}

        width = WIDTH+adjust
        times = offset+np.repeat(DELAYS, 4)[:, None]
        avg = matrices(offset, width)
        reference = matrices(0., WIDTH) if offset or adjust else avg
        start, end = matrices(offset, 0.), matrices(offset+width, 0.)
        a = avg["response_K_W"]
        at = avg["clock_slope_K_W"]/times
        aw = (end["response_K_W"]-a)/width
        first = start["clock_slope_K_W"]/times
        last = end["clock_slope_K_W"]/(times+width)
        att = (last-first)/width
        atw = (last-at)/width
        aww = (last-2*aw)/width
        coeff = [u*at, v*aw, .5*u**2*att, u*v*atw, .5*v**2*aww]
        vertices, losses = hull(a, coeff)
        # Q exp(-h Q) <= 1/(e h), spend 1/4 of earliest delay.
        low = matrices(offset-u, width-v, radius=.25)
        h = .25*(times-u)
        extra = (low["clock_tail_K_W"]+low["clock_quadratic_K_W"]
                 *((u+v)/(times-u))**2*(u+v)/(3*np.e*h))
        overrun = -np.inf
        for s, t in ([(0., 0.)] if offset or adjust else SIGNS+[(1/3, -.5)]):
            direct = matrices(offset+s*u, width+t*v, 40, 0.)["response_K_W"]
            approx = a+sum(w*c for w, c in zip((s, t, s*s, s*t, t*t), coeff))

            def weights(x):
                return np.array([(1-x)**2, 2*(1-x*x), (1+x)**2])/4

            replay = np.einsum("k,kij->ij", np.kron(weights(s), weights(t)), vertices)
            np.testing.assert_allclose(replay, approx, rtol=0., atol=1e-18)
            overrun = max(overrun, np.max(abs(direct-approx)-extra))
        assert overrun <= 1e-18
        for k, center in enumerate(pair):
            problem = table(training=train[1:], targets=record["training"][1:], tolerance=1e-9,
                            base=np.array(record["target"]["deposited_W"])/total,
                            limit=np.nextafter(record["relative_l1"]+1e-9, np.inf),
                            transfer_K=reference["response_K_W"],
                            tails_K=reference["tail_K_W"], reference=center/total,
                            budget_K=1e-12, signed_projection_K=np.sign(mode@center)*mode*total,
                            weak_K=1e-12)
            b = np.array(problem["bands"])
            for i, (loss, row) in enumerate(zip(losses, extra), len(train)-1):
                margin = q(loss)+q(max(row))+q(1e-18)
                b[i] = [np.nextafter(float(q(b[i, 0])-margin), -np.inf),
                        np.nextafter(float(q(b[i, 1])+margin), np.inf)]
            full = np.repeat([problem["matrix"]], 9, axis=0)
            full[:, len(train)-1:-1] = vertices
            cert = separate(vertices=full, bands=b, base=problem["base"], limit=problem["limit"])
            yield dict(pair=record["pair"], weights=record["weights"], axis=record["axis"],
                       n=record["n"], mode=MODES[j+5], endpoint=k, trigger=u, width=v,
                       overrun_K=overrun, remainder_K=extra.max(), certificate=cert)


if __name__ == "__main__":
    for row in map(json.loads, sys.stdin):
        for result in cases(row):
            print(json.dumps(result, allow_nan=False), flush=True)
