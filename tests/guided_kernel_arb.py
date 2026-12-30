"""Direct matrix and independent perturbed-layer recursion checks."""
import numpy as np
from flint import arb, ctx
from os_photonics.guided_ramp_arb import _kernel, _lower
from os_photonics.guided_thermal_report import example
from os_photonics.guided_feedback import pump_jacobian


def run():
    data = example("weighted")
    n = 64
    i = np.arange(n)
    left, right, x = (i+2)**2, 3*n-i, (i+1)%5
    direct = left[np.maximum.outer(i, i)]*right[np.minimum.outer(i, i)]@x
    fast = _kernel(*[list(map(arb, v.tolist())) for v in (left, right, x)])
    assert all(a == int(b) for a, b in zip(fast, direct))
    for lo in (0, 5, 15, 19, 20):
        q = np.array(list(map(float, _lower(arb(lo), n, refine=True))))[::-1]/n
        for u in (i/(n-1), i%2, np.ones(n), np.zeros(n), (i*3+5)%7/6):
            fractions = pump_jacobian(**data["pump"], temperature_K=300+lo+(20-lo)*u)[0]
            assert np.all((q > 0) & (q < fractions))


if __name__ == "__main__":
    with ctx.workprec(96):
        run()
