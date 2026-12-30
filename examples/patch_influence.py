"""Fixed strip transfer and separate common-influence feasibility checks."""
import json
from pathlib import Path
from os_photonics.patch_influence import patch_influence, verify_patch_influence
from os_photonics.patch_observable import patch_observable
from os_photonics.guided_strip import guided_strip
from guided_strip import L, WIDTHS, BASE
from patch_observable import rectangle, guided_model, guided_sensor


def observation(w):
    ref = guided_strip(**BASE, strip_m=[0, w*L], modes=50000)
    d = ref["opd_m"]["joint"]
    t = ref["tail_m"]["joint"]+1e-20
    return dict(source=f"continuum strip {w}", interval=[d-t, d+t],
                footprint=rectangle(0, w*L, L), flux_W_m2=[BASE["flux_W_m2"]]*4,
                traction_Pa=[[0, 0, BASE["pressure_Pa"]]]*4)


def control():
    # Unit square, q=1. Any one heat calibration must assign the
    # same value to both exposures, even if each fits by itself.
    square = rectangle(0, 1)
    sensor = dict(square, source="analytic", unit="K", heat_per_W=[1]*4,
                  force_per_N=[[0]*3]*4,
                  absolute_error=dict(heat_per_W=[1]*4, force_per_N=[[0]*3]*4))
    row = dict(source="uniform", footprint=square, flux_W_m2=[1]*4, traction_Pa=[[0]*3]*4)
    obs = [dict(row, interval=pair) for pair in ([0, .5], [1, 2])]
    for case in obs:
        assert patch_influence(sensitivity=sensor, observations=[case])["status"] == "compatible"
    result = patch_influence(sensitivity=sensor, observations=obs)
    assert result["status"] == "incompatible"
    assert result["separator"]["model"] == [0, 0]
    short = dict(sensor, **rectangle(0, .5))
    missing = patch_influence(sensitivity=short, observations=obs)
    assert missing["status"] == "unresolved" and missing["missing_sensitivity_m2"] == [.5, .5]


def study():
    model, _, left, right = guided_model(None)
    sensor = guided_sensor(model, left, right)
    sensor["absolute_error"] = dict(heat_per_W=[.25*abs(v) for v in sensor["heat_per_W"]],
                                    force_per_N=[[.25*abs(v) for v in row] for row in sensor["force_per_N"]])
    train = [observation(w) for w in WIDTHS]
    live = patch_influence(sensitivity=sensor, observations=train)
    assert live["status"] == "compatible"
    archive = json.loads(Path(__file__).with_suffix(".json").read_text())
    saved = archive["sensitivity"]
    for field, tolerance in (("heat_per_W", 1e-21), ("force_per_N", 1e-12)):
        for v, w in zip(saved[field], sensor[field]):
            if isinstance(v, list):
                assert max(abs(i-j) for i, j in zip(v, w)) < tolerance
            else:
                assert abs(v-w) < tolerance
    fit = verify_patch_influence(sensitivity=saved, observations=train, certificate=archive["witness"])
    assert fit["status"] == "compatible"
    print("training", fit["predicted"])
    held = [observation(w) for w in (.125, .25, .375, .5, .75, .875)]
    for obs, expected in zip(held, (False, False, True, False, False, True)):
        frozen = dict(saved, heat_per_W=fit["heat_per_W"], force_per_N=fit["force_per_N"])
        del frozen["absolute_error"]
        case = dict(obs)
        low, high = case.pop("interval")
        d = patch_observable(**case, retained=case["footprint"], sensitivity=frozen)["full"]["value"]
        assert not low <= d <= high
        print(obs["source"], d, [low, high], low <= d <= high)
        updated = patch_influence(sensitivity=sensor, observations=train+[obs])
        assert updated["status"] == ("compatible" if expected else "incompatible")
        print(updated["status"], updated.get("separator"))
    joint = patch_influence(sensitivity=sensor, observations=train+held)
    print("all", joint)
    assert joint["status"] == "incompatible"
    cert = dict(status="incompatible", separator=dict(weights=[0, 0, -128, 0, 0, 47, 0, 0]))
    result = verify_patch_influence(sensitivity=sensor, observations=train+held, certificate=cert)
    assert result["status"] == "incompatible"
    print("integer check", result["separator"])
    cert["separator"]["weights"] = [0]*8
    assert verify_patch_influence(sensitivity=sensor, observations=train+held,
                                  certificate=cert)["status"] == "unresolved"


if __name__ == "__main__":
    control()
    study()
