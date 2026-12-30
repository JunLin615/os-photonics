"""Replay frozen strip predictions before evaluating their continuum targets."""
from patch_forecast import predict, observation, influence, TRAIN, TEST, rectangle
from os_photonics.patch_influence import patch_influence, verify_patch_influence
from os_photonics.patch_forecast import patch_forecast


def control():
    square = rectangle(0, 1)
    sensor = dict(square, source="analytic", unit="K", heat_per_W=[1]*4,
                  force_per_N=[[0]*3]*4,
                  absolute_error=dict(heat_per_W=[1]*4, force_per_N=[[0]*3]*4))
    row = dict(source="uniform", footprint=square, flux_W_m2=[1]*4, traction_Pa=[[0]*3]*4)
    double = dict(row, flux_W_m2=[2]*4)
    over = dict(row, footprint=rectangle(0, 1.5))
    training = [dict(row, interval=[.5, 1.25])]
    result = patch_forecast(sensitivity=sensor, observations=training, forecasts=[double, over])
    known, missing = result["forecasts"]
    print("analytic", known["outer"], known["inner"])
    assert known["outer"][0] <= 1 <= known["inner"][0] <= 1+1e-10
    assert 2.5-1e-10 <= known["inner"][1] <= 2.5 <= known["outer"][1]
    assert missing["status"] == "unresolved" and missing["missing_sensitivity_m2"] == .5
    try:
        patch_forecast(sensitivity=sensor, observations=training, forecasts=training)
    except ValueError:
        pass
    else:
        raise AssertionError("forecast accepted targets")


def study():
    result = predict()
    tests = [observation(w) for w in TEST]
    for w, item, obs in zip(TEST, result["forecasts"], tests):
        a, b = obs["interval"]
        lo, hi = item["inner"]
        outer = item["outer"]
        assert outer[0] <= lo <= a <= b <= hi <= outer[1]
        assert max(lo-outer[0], outer[1]-hi) < 1e-20
        def error(bounds):
            return max(abs(v/t-1) for v in bounds for t in (a, b))
        print("Target", w, [a, b], "nominal and family relative limits",
              error(item["nominal"]), error(outer))
        if w in (.0625, .9375):
            assert item["nominal"][0] > .95*b
            assert hi > .95*b
        else:
            assert max(error(item["nominal"]), error(outer)) <= .05
    # Separate post-hoc question. Individual ranges can use distinct calibrations.
    combined = [observation(w) for w in TRAIN]+tests
    sensor = influence(8)
    fit = patch_influence(sensitivity=sensor, observations=combined)
    assert fit["status"] == "incompatible"
    weights = [0, 0, 33, 24, 8, -2, 0, 0, -20, -32, -16, 0, 0, 0, 0]
    cert = dict(status="incompatible", separator=dict(weights=weights))
    verified = verify_patch_influence(sensitivity=sensor, observations=combined, certificate=cert)
    assert verified["status"] == "incompatible"
    print("Joint refit", verified["status"], verified["separator"])


if __name__ == "__main__":
    control()
    study()
