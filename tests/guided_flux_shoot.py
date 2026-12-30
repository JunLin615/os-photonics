"""Nonzero-frequency feedback, conditioning and material-range controls."""
from os_photonics.guided_depth_harmonic import depth_harmonic
from os_photonics.guided_flux_shoot import flux_shoot
from os_photonics.guided_cycle import example


def check():
    data = example()
    args = dict(pump=data["pump"], thermal=data["thermal"], bath_K=300.,
                incident_W=.2, peak_W=.002, frequency_Hz=40000.)
    controls = dict(steps=256, steady_steps=512, steady_limit=1e-11, condition_limit=1e12,
                    residual_limit=1e-10)
    for frozen in (False, True):
        v = flux_shoot(**args, **controls, frozen=frozen)
        r = depth_harmonic(**args, nodes=33, tolerance=1e-9, max_nodes=2049, frozen=frozen)
        assert v["status"] == r["status"] == "computed"
        assert v["steady_power_defect_W"] < 1e-9 and v["steady_field_defect"] < 1e-8
        for key, limit in (("top_K", 1e-7), ("absorbed_W", 1e-9), ("support_W", 1e-9)):
            assert abs(r[key]-v[key]) <= limit
        assert (abs(v["absorbed_W"].imag) < 1e-10) == frozen
        assert abs(v["support_W"]-v["absorbed_W"]) > 1e-6
    restricted = flux_shoot(**args, **dict(controls, condition_limit=1.01))
    assert restricted["stage"] == "conditioning" and "top_K" not in restricted
    for upper, stage in ((303., "steady"), (304.06, "harmonic")):
        case = dict(args, pump=dict(args["pump"], valid_K=[300., upper]))
        row = flux_shoot(**case, **controls)
        assert row["status"] == "unresolved_range" and row["stage"] == stage


if __name__ == "__main__":
    check()
