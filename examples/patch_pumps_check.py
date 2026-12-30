"""Check the frozen 700 nm prediction using an independent continuum target."""
from fractions import Fraction as Q
from math import isclose
from os_photonics import session
from os_photonics.patch_span import patch_span
from patch_pumps import predict, reference, rectangle, pump


def control():
    square = rectangle(0, 1)
    sensor = dict(square, unit="m", source="unrestricted", heat_per_W=[0]*4,
                  force_per_N=[[0]*3]*4)
    train = dict(source="heat and pressure", footprint=square, flux_W_m2=[2]*4,
                 traction_Pa=[[0, 0, 3]]*4, interval=[0, 1])
    other = dict(source="pressure", footprint=square, flux_W_m2=[0]*4,
                 traction_Pa=[[0, 0, 1]]*4, interval=[1, 2])
    goal = dict(source="heat", footprint=square, flux_W_m2=[1]*4, traction_Pa=[[0]*3]*4)
    result = patch_span(sensitivity=sensor, observations=[train], forecast=goal)
    assert result["status"] == "unspanned"
    weights = [Q(1, 3), Q(1, 6), Q(1, 3), Q(1, 6)]
    changes = dict(heat=Q(0), z=Q(0))
    for term in result["shift"]:
        changes[term["component"]] += weights[term["node"]]*Q(term["increment"])
    assert changes["heat"] == 1 and 2*changes["heat"]+3*changes["z"] == 0
    result = patch_span(sensitivity=sensor, observations=[train, other], forecast=goal)
    assert result["weights"] == ["1/2", "-3/2"]
    assert result["outer"] == [-3, -1]


def study(run):
    test, forecasts = predict(run)
    target = reference(test)
    print("700 nm target", target)
    for item in forecasts:
        assert item["inner"][0] <= target[0] <= target[1] <= item["inner"][1]
        for key in ("nominal", "outer"):
            error = max(abs(v/d-1) for v in item[key] for d in target)
            assert error <= .05
            print(key, "relative error upper estimate", error)
    def width(item):
        a, b = item["outer"]
        return b-a
    print("Width ratio", width(forecasts[0])/width(forecasts[1]))
    # R=.8 is 1.68 times R=.5 minus .68 times R=1/17. Since both
    # coefficients sum to unity the entire load relation follows.
    first, second = [reference(pump(w, run)) for w in (532, 450)]
    analytic = [1.68*first[i]-.68*second[1-i] for i in (0, 1)]
    for x, y in zip(analytic, forecasts[1]["outer"]):
        assert isclose(x, y, rel_tol=1e-12)


if __name__ == "__main__":
    control()
    with session() as run:
        study(run)
