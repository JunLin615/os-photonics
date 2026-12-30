"""Joint offset fit and holdout transfer. #7 8233327031."""
from itertools import product
import json
import numpy as np
from scipy.optimize import brentq
from os_photonics import session
from probe_correlation import reading, airy


def trial(run, train, linear, truth, factor):
    nm = [150, 300, 450, 600]
    held = [460, 720, 900]
    waves = np.array(train+held)
    ids = [f"p{x}" for x in waves]
    b = .12*(waves-600)/300 if linear else np.full(len(waves), .05)
    power = airy(waves[:, None], np.array(nm))
    n = len(train)
    groups = {"fit": (slice(None, n), .8), "holdout": (slice(n, None), -.6)}
    corr = {}
    for split, (section, rho) in groups.items():
        ix = np.arange(len(ids[section]))
        matrix = rho**abs(ix[:, None]-ix)
        corr[split] = dict(order=ids[section][::-1], matrix=matrix[::-1, ::-1].tolist())

    def profile(y, i, split):
        section = groups[split][0]
        m = np.array(corr[split]["matrix"])[::-1, ::-1]
        x, d = (power[section, i]-y[section])/.01, b[section]/.01
        den = d@np.linalg.solve(m, d)
        best = np.clip(-x@np.linalg.solve(m, d)/den, -1., 1.) if den else 0.

        def cost(u):
            v = x+d*u
            return v@np.linalg.solve(m, v)
        return best, cost

    reference = None
    for drift in (0., .25):
        y = power[:, truth]+factor*b
        y[n:] += drift*b[n:]
        observations = [dict(reading(int(w)), value=float(value), split="fit" if j < n else "holdout",
                             kind="synthetic", specimen="film", source="Airy", instrument="offset")
                        for j, (w, value) in enumerate(zip(waves, y))]
        case = dict(task="calibrate", observations=observations, correlations=corr, delta_chi2=4,
                    candidates=[dict(substrate_n=1, layers=[dict(n=2, thickness_nm=d)]) for d in nm])
        bias = dict(order=ids[::-1], coefficients=b[::-1].tolist())
        result = run(dict(case, observation_bias=bias))["result"]
        observed = {row["index"]: row for row in result["scores"]}
        fitted = [(r["fit_chi2"], r["bias"]["compatible"]) for r in observed.values()]
        if reference is not None:
            assert fitted == reference
        reference = fitted
        errors = []
        for i in range(4):
            u, cost = profile(y, i, "fit")
            v, check = profile(y, i, "holdout")
            item = observed[i]
            errors.extend([abs(item["fit_chi2"]-cost(u)), abs(item["holdout_chi2"]-check(u))])
            if cost(u) > 4:
                assert item["bias"]["compatible"] is None
                continue
            lo, hi = [edge if cost(edge) <= 4 else brentq(lambda z: cost(z)-4, *sorted((u, edge)))
                      for edge in (-1., 1.)]
            report = item["bias"]
            errors.extend(abs(np.array(report["compatible"])-[lo, hi]))
            errors.extend([abs(check(np.clip(v, lo, hi))-report["holdout"]["min"]),
                           abs(max(check(lo), check(hi))-report["holdout"]["max"])])
        assert max(errors) <= 1e-7
        true = observed[truth]["bias"]
        lo, hi = true["compatible"]
        naive = run(case)["result"]
        yield dict(train=train, linear=linear, truth=truth, factor=factor, drift=drift,
                   retained=result["retained"], naive=naive["retained"], bias=true,
                   covered=lo <= factor <= hi, held=true["holdout"]["min"] <= 4,
                   max_error=max(errors))


if __name__ == "__main__":
    with session() as run:
        for args in product(([510, 810], [400, 565], [600]), (False, True), range(4), (-1., -.4, 0., .7, 1.)):
            for r in trial(run, *args):
                print(json.dumps(r, allow_nan=False))
