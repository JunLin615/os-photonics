"""Temporal floor and coupled absorption comparisons."""
import numpy as np
from flint import arb, ctx
from os_photonics.guided_feedback import pump_jacobian
from os_photonics.guided_ramp_arb import _lower, check
from os_photonics.guided_thermal_report import example


def run():
    pump = example("weighted")["pump"]
    z = np.linspace(0., 1., 64)
    for lo in (0, 5, 15, 19):
        old = _lower(arb(lo), 64, refine=True)
        new = _lower(arb(lo), 64, refine=True, coupled=True)
        assert all(a > b for a, b in zip(new, old))
        for profile in (z, 1-z, np.ones(64), np.zeros(64)):
            fractions = pump_jacobian(**pump, temperature_K=300+lo+(20-lo)*profile)[0]
            assert min(fractions-np.array(list(map(float, new)))[::-1]/64) > 0
    for steps in (24, 48, 96):
        result = check(64, ".04", 2, refine=True, multiple=True, preheat=True,
                       coupled=True, steps=steps)
        assert result["status"] == "exit"
        elapsed = arb(result["elapsed_s"])
        period = arb(result["prior_s"])
        assert elapsed.overlaps(period*5*result["step"]/(8*steps))
    for steps in (0, True, 2.5):
        with np.testing.assert_raises(ValueError):
            check(64, steps=steps)


if __name__ == "__main__":
    with ctx.workprec(96):
        run()
