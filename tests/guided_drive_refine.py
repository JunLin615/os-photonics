"""Geometric cover checks and reduction to the exact sinusoidal drive."""
from itertools import combinations
import numpy as np
from os_photonics.guided_drive_region import _refine
from os_photonics.guided_thermal_report import assess, example


def check():
    def run(m, a, dm, da):
        return dict(mean_W=m, amplitude_W=a, half_width_W=[dm, da],
                    status="excluded" if m-dm >= .5 else "unresolved_overlap")

    leaves = [dict(run(.5, .5, .5, .5), fraction=1.)]
    history = _refine(leaves, run, 12, .2)
    assert len(history) == 12 and len(leaves) == 13
    assert all(r["status"] != "excluded" for r in history)
    assert sum(r["fraction"] for r in leaves if r["status"] == "excluded") == .5
    for row in leaves:
        dm, da = row["half_width_W"]
        assert row["fraction"] == 4*dm*da
        assert dm <= row["mean_W"] <= 1-dm and da <= row["amplitude_W"] <= 1-da
    for u, v in combinations(leaves, 2):
        assert any(abs(u[k]-v[k]) >= u["half_width_W"][i]+v["half_width_W"][i]
                   for i, k in enumerate(["mean_W", "amplitude_W"]))

    nominal = dict(example("weighted"), peak_W=.27, interpolate=True, moment=True)
    fixed = assess(**nominal)
    aligned = assess(**dict(nominal, drive_errors_W=[0.]*3, align_peak=True))
    assert fixed["status"] == aligned["status"] == "unique_in_box"
    assert fixed["physical_front_peak_K"] == aligned["physical_front_peak_K"]
    with np.testing.assert_raises(ValueError):
        assess(**dict(example("region"), amplitude_scale=0.))


if __name__ == "__main__":
    check()
