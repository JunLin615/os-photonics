"""Nonuniform transfer matrix checks over all restricted temperature boxes."""
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx
from os_photonics.guided_illuminated import _gains
from os_photonics.guided_pulse_box import test_box as check_box


def run():
    absorbed = run_path(str(Path(__file__).with_name("guided_illuminated.py")))["absorbed"]
    with ctx.workprec(96):
        for n, ceiling in product((64, 256), range(1, 21)):
            heat, feedback, _, local, cells, total, peak = _gains(n, 96, ceiling)
            for thickness, sign in product((.995, 1.005), (-1, 1)):
                error = [sign*1e-4*((-1)**i+1j*(-1)**(i//3)) for i in range(n)]
                profile = [ceiling*(i % 17)/16 for i in range(n)]
                step = ceiling/100
                other = [x+step if x <= ceiling/2 else x-step for x in profile]
                a, b = [absorbed(p, thickness, error) for p in (profile, other)]
                resistance = [(110+(101/15)*thickness*(i+1)/n)/.995 for i in range(n)]
                capacity = 1.717e-9*thickness*.995/n
                for values in (a, b):
                    assert min(values) >= 0 and sum(values) <= float(total)
                    assert max(values)/capacity <= float(peak)
                    assert sum(v*r for v, r in zip(values, resistance)) <= float(heat)
                diff = [abs(x-y)/step for x, y in zip(a, b)]
                assert all(x <= float(y) for x, y in zip(diff, cells))
                assert max(diff)/capacity <= float(local)
                assert sum(v*r for v, r in zip(diff, resistance)) <= float(feedback)
    case = dict(period_ns=50000, on_ns=500, peak_mW=600)
    assert check_box(**case, ceiling_K=20)["status"] == "unique_in_box"
    assert check_box(**case, ceiling_K=1)["status"] == "unresolved"
    for limit in (0, -1, True, 21):
        try:
            check_box(**case, ceiling_K=limit)
        except ValueError:
            continue
        raise AssertionError(limit)


if __name__ == "__main__":
    run()
