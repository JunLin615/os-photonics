"""Shared clock with known reference lifetime interval. #7 8237116318."""
from decimal import Decimal as D, localcontext
from itertools import product
import json
from os_photonics.step_transfer import solve


def study():
    for clock, radius, noise in product((".98", "1", "1.02"), ("0", ".001", ".1"),
                                        ("1e-12", "1e-9")):
        def sample(tau):
            with localcontext() as ctx:
                ctx.prec = 60
                values = [D("3e-7")+D("1e-7")*(1-(-D(5*i)*D(clock)/tau).exp())
                          for i in range(3)]
            return dict(readings_K=values, errors_K=[2*D(noise)]*3, interval_s=5e-9)

        ref = dict(sample(4), lifetime_s=[D("4e-9")*(1+s*D(radius)) for s in (-1, 1)])
        out = solve(target=sample(5), references=[ref])
        independent = solve(target=sample(5), references=[])
        assert independent["lifetime_s"] == [0, None]
        lo, hi = out["lifetime_s"]
        yield dict(clock=float(clock), reference_radius=float(radius), noise_K=float(noise),
                   covered=lo <= 5e-9 and (hi is None or hi >= 5e-9),
                   tight=lo >= 4.75e-9 and hi is not None and hi <= 5.25e-9, **out)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
