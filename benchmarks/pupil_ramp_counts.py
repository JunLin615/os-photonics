"""Fixed-total two-port count allocation and structured drift. #7 8234263457."""
from fractions import Fraction as F
from pathlib import Path
import json
import numpy as np
from os_photonics.pupil_moment_channel import design
from os_photonics.ramp_curvature import coefficients
from os_photonics.ramp_counts import interval, allocate
from os_photonics.ramp_shape import _compose


def study(raw, n, rng):
    model = raw["model"]
    plan = design(**model)
    edges = [F(2*i, n)-1 for i in range(n+1)]
    means, weights, error = [], [], F(0)
    for coeff, powers in zip(plan["coefficients"], raw["powers"]):
        p = [F(x)*d for x, d in zip(powers, (3, F(3, 2), F(3, 2), 3))]
        rows = coefficients(edges=edges, knots=raw["knots"], density=p)
        for a, b, (x, y, rem) in zip(edges, edges[1:], rows):
            q = _compose(list(map(F, coeff)), a, b-a)
            first = sum(c/(j+2) for j, c in enumerate(q))
            means.extend([2*(sum(c/(j+1) for j, c in enumerate(q))-first), 2*first])
            weights.extend([x, y])
            error += 100*rem
    target = float(F(plan["nominal_contrast"]))
    scale = float(F(plan["scale_W"]))
    baseline = model["nominal_W"][0]-model["residual_W"]
    w = np.array(weights, float)
    bias = np.tile([.0002, -.0002], len(w)//2)
    probability = (1+np.array(means, float)+bias)/2
    assert np.all((probability >= 0) & (probability <= 1))
    for total in (10**8, 10**9, 10**10, 10**11):
        for name, choice in (("uniform", np.ones(len(w))), ("weighted", w)):
            counts = np.array(allocate(weights=choice, total=total))
            assert counts.sum() == total
            plus = rng.binomial(counts, probability, (256, len(w)))
            center = (2*plus/counts-1)@w
            for shared in (True, False):
                modes = [bias] if shared else np.diag(bias)
                r = interval(weights=w, counts=list(zip(plus[0], counts-plus[0])),
                             risk=.01, bias_modes=modes, remainder=error)
                assert abs(center[0]-r["center"]) < 1e-14
                radius = r["noise"]+r["drift"]+r["remainder"]
                yield dict(n=n, total=total, scheme=name, shared=shared, first=r,
                           missed=int((abs(center-target) > radius).sum()),
                           positive=int((baseline+scale*(center-radius-target) > 0).sum()))


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"os_photonics"/"pupil_channel_pair_example.json"
    raw = json.loads(path.read_text())["calibration"]
    rng = np.random.Generator(np.random.PCG64(612))
    for n in (8, 16, 32, 64, 128, 12, 24, 20, 40):
        for r in study(raw, n, rng):
            print(json.dumps(r, allow_nan=False))
