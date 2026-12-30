"""Exact two-ramp curvature control and C2 witnesses. #7 8234216421."""
from fractions import Fraction as F
import json
from pathlib import Path
from os_photonics.pupil_moment_channel import design
from os_photonics.ramp_shape import _compose
from os_photonics.ramp_curvature import coefficients, bump, derivative, peak


def run(raw, n):
    model = raw["model"]
    plan = design(**model)
    knots = list(map(F, raw["knots"]))
    edges = [F(2*i, n)-1 for i in range(n+1)]
    q = bump()
    top, bend = peak(q), peak(derivative(derivative(q)))
    assert all(sum(x/(j+m) for j, x in enumerate(q)) == 0 for m in (1, 2))
    sensitivity = F(0)
    terms = []
    for state, (coeff, powers) in enumerate(zip(plan["coefficients"], raw["powers"])):
        p = [F(x)*d for x, d in zip(powers, (3, F(3, 2), F(3, 2), 3))]
        rows = coefficients(edges=edges, knots=knots, density=p)
        sensitivity += sum(row[2] for row in rows)
        for i, (a, b) in enumerate(zip(edges, edges[1:])):
            if not rows[i][2]:
                continue
            h = b-a
            slack = 1-peak(_compose(list(map(F, coeff)), a, h))
            assert slack >= 0
            integral = F(0)
            for l, r, x, y in zip(knots, knots[1:], p, p[1:]):
                u, v = (max(a, l)-a)/h, (min(b, r)-a)/h
                if u >= v:
                    continue
                slope = (y-x)/(r-l)
                def moment(m):
                    return sum(c*(v**(j+m)-u**(j+m))/(j+m) for j, c in enumerate(q))
                integral += h*((x+slope*(a-l))*moment(1)+slope*h*moment(2))
            terms.append((state, i, integral, min(F(1, 2), slack)/top, h*h/bend))
    low, high = map(F, model["nominal_W"])
    scale, margin = F(plan["scale_W"]), F(model["residual_W"])
    for limit in (1, 100, 10000, 1000000):
        witness = []
        change = F(0)
        for state, i, value, height, curvature in terms:
            amp = min(height, limit*curvature)*(-1 if value > 0 else 1)
            change += amp*value
            witness.append([state, i, str(amp)])
        assert -limit*sensitivity <= change <= 0
        lower = low-margin-scale*limit*sensitivity
        upper = high+margin+scale*change
        yield dict(cells=n, curvature=limit, lower_W=float(lower), witness_upper_W=float(upper),
                   amplitudes=witness, status="positive" if lower > 0 else
                   "reversal" if upper < 0 else "unresolved")


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"os_photonics"/"pupil_channel_pair_example.json"
    raw = json.loads(path.read_text())["calibration"]
    for n in (8, 16, 32, 64, 128, 12, 24, 20, 40):
        for row in run(raw, n):
            print(json.dumps(row, allow_nan=False))
