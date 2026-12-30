"""Common trigger delay and exposure duration. Registration #7 8232074958."""
from itertools import product
import json
import sys
import numpy as np
from heat_clock import boxes, entries, L, MODES, DELAYS, response, q
from os_photonics.readout_sign import table
from os_photonics.source_hull import separate

WIDTH = .008
SIGNS = list(product((-1, 1), repeat=2))


def expand(problem, shift, width, extra, u, v):
    a = np.array(problem["matrix"])
    b = np.array(problem["bands"])
    first = len(a)-len(shift)-1
    vertices = np.repeat(a[None], 4, axis=0)
    for i, (dt, dw, error) in enumerate(zip(shift, width, extra), first):
        loss = 0
        for row, (s, t) in zip(vertices, SIGNS):
            for j, (x, y) in enumerate(zip(dt, dw)):
                exact = q(a[i, j])+s*q(u)*q(x)+t*q(v)*q(y)
                row[i, j] = float(exact)
                loss = max(loss, abs(q(row[i, j])-exact))
        margin = loss+q(max(error))+q(1e-18)
        b[i] = [np.nextafter(float(q(b[i, 0])-margin), -np.inf),
                np.nextafter(float(q(b[i, 1])+margin), np.inf)]
    return vertices, b


def cases(record):
    for train, mode, j, pair in entries(record):
        src, regions = boxes(record["target"], j == 6)
        total = record["total_W"]
        units = 1e6*L**2

        def matrices(offset, duration, order=32, radius=0.):
            data = [response(length_m=L, conductivity_W_mK=1., capacity_J_m3K=1e6,
                             sources_m=src, receivers_m=regions[:4], order=order,
                             time_s=(delay+offset)*units, duration_s=duration*units,
                             clock_radius=radius) for delay in DELAYS]
            return {k: total*np.vstack([r[k] for r in data]) for k in data[0]}

        times = np.repeat(DELAYS, 4)[:, None]
        nominal = matrices(0., WIDTH, radius=.001)
        a = nominal["response_K_W"]
        shift = nominal["clock_slope_K_W"]/times
        width = (matrices(WIDTH, 0.)["response_K_W"]-a)/WIDTH
        for u in (1e-6, 1e-5, 1e-4):
            v = 2*u
            # For every integration fraction s, the earliest argument
            # is T-u+s(W-v). A further 0.1% shift only enlarges the bound.
            low = matrices(-u, WIDTH-v, radius=.001)
            extra = low["clock_tail_K_W"]+low["clock_quadratic_K_W"]*((u+v)/(times-u))**2
            error = -np.inf
            midpoint = np.zeros(len(pair))
            for s, t in SIGNS:
                test = matrices(s*u, WIDTH+t*v, order=40)
                direct = test["response_K_W"]
                error = max(error, np.max(abs(direct-a-s*u*shift-t*v*width)-extra))
                proxy = matrices(s*u+t*v/2, WIDTH, order=40)
                diff = abs((direct-proxy["response_K_W"])@pair.T/total)
                rem = (test["tail_K_W"]+proxy["tail_K_W"])@pair.T/total
                midpoint = np.maximum(midpoint, np.max(diff+rem, axis=0))
            assert error <= 1e-18
            for k, center in enumerate(pair):
                problem = table(training=train[1:], targets=record["training"][1:], tolerance=1e-9,
                                base=np.array(record["target"]["deposited_W"])/total,
                                limit=np.nextafter(record["relative_l1"]+1e-9, np.inf),
                                transfer_K=a, tails_K=nominal["tail_K_W"], reference=center/total,
                                budget_K=1e-12, signed_projection_K=np.sign(mode@center)*mode*total,
                                weak_K=1e-12)
                vertices, bands = expand(problem, shift, width, extra, u, v)
                cert = separate(vertices=vertices, bands=bands, base=problem["base"],
                                limit=problem["limit"])
                yield dict(pair=record["pair"], weights=record["weights"], axis=record["axis"],
                           n=record["n"], mode=MODES[j+5], endpoint=k, trigger=u, width=v,
                           midpoint_error_K=midpoint[k], overrun_K=error, certificate=cert)


if __name__ == "__main__":
    for row in map(json.loads, sys.stdin):
        for result in cases(row):
            print(json.dumps(result, allow_nan=False), flush=True)
