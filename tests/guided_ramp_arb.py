"""Optical reflection-recursion controls plus a precision comparison."""
import numpy as np
from flint import arb, ctx
from os_photonics.guided_feedback import pump_jacobian
from os_photonics.guided_thermal_report import example
from os_photonics.guided_ramp_arb import _lower, check


def run():
    data = example("weighted")
    n = 64
    y = np.linspace(0., 1., n)
    baseline = None
    for bits in (96, 160):
        with ctx.workprec(bits):
            for lo in (0, 10, 19, 20):
                lower = np.array(list(map(float, _lower(arb(lo), n))))[::-1]/n
                assert min(lower) > 0
                for t in (y, 1-y, np.arange(n)%2, np.zeros(n), np.ones(n)):
                    fractions = pump_jacobian(**data["pump"], temperature_K=300+lo+(20-lo)*t)[0]
                    assert min(fractions-lower) > 0.
            rows = [check(n), check(n, ".02", 1), check(n, ".08", 1)]
            assert [r["status"] for r in rows] == ["exit", "exit", "unresolved"]
            steps = [r["step"] for r in rows]
            assert baseline is None or steps == baseline
            baseline = steps
            for row in rows[:2]:
                assert arb(row["comparison_rise_K"]) > arb("20.00001")
            with np.testing.assert_raises(ValueError):
                check(n, ".03", 5)


if __name__ == "__main__":
    run()
