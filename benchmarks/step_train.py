"""Worst readout perturbations for a synthetic step. #7 8236643210."""
from decimal import Decimal, localcontext
from itertools import product
import json
from os_photonics.step_train import solve


def study():
    for tau, dt, sign, radius, n in product(
            (0.5, 5, 50, 1.7), (1, 5, 10), (-1, 1), ("1e-12", "1e-9"), (3, 5, 9, 17)):
        with localcontext() as ctx:
            ctx.prec = 60
            values = [Decimal("3e-7")+sign*Decimal("1e-7") *
                      (1-(-Decimal(i*dt)/Decimal(str(tau))).exp()) for i in range(n)]
        out = solve(readings_K=values, errors_K=[2*Decimal(radius)]*n,
                    interval_s=Decimal(dt).scaleb(-9), clock_radius=.001)
        low, high = out["lifetime_s"]
        truth = tau*1e-9
        yield dict(tau_ns=tau, interval_ns=dt, sign=sign, error_K=float(radius),
                   count=n, covered=low <= truth and (high is None or truth <= high),
                   tight=low >= .95*truth and high is not None and high <= 1.05*truth,
                   **out)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
