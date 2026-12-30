"""Shared gain and offset, gate partition identity, and rational witness replay."""
from fractions import Fraction
import json
from os_photonics.guided_gate_fit import gate_fit
from os_photonics.guided_thermal_report import example, assess


def run():
    case = example("gate_floor")
    inputs = {k: case[k] for k in ("readings", "gain", "offset_W", "slew_W_s", "step_s", "rounds")}
    row = json.loads(json.dumps(gate_fit(**inputs, split=4)))
    assert row["status"] == "witness"
    t, p = ([Fraction(x) for x in row[key]] for key in ("time_s", "power_W"))
    g, b = Fraction(row["gain"]), Fraction(row["offset_W"])
    assert min(p) >= 0 and case["gain"][0] <= g <= case["gain"][1]
    assert case["offset_W"][0] <= b <= case["offset_W"][1]
    for i, dt in enumerate(y-x for x, y in zip(t, t[1:])):
        assert dt > 0 and abs(p[i+1]-p[i]) <= dt*Fraction(case["slew_W_s"])
    for center, w, _, y, e in case["readings"]:
        a = t.index(Fraction(center)-Fraction(w)/2)
        z = t.index(Fraction(center)+Fraction(w)/2)
        # Simpson's rule on every straight segment, independent of prefix sums.
        area = Fraction(0)
        for i in range(a, z):
            mid = (p[i]+p[i+1])/2
            area += (t[i+1]-t[i])*(p[i]+4*mid+p[i+1])/6
        assert abs(g*area/Fraction(w)+b-Fraction(y)) <= Fraction(e)
    conflict = [[.5, 1., 0., .6, .01], [1.5, 1., 0., .6, .01], [1., 2., 0., .9, .01]]
    update = dict(readings=conflict, slew_W_s=1.)
    assert assess(**dict(case, **update))["status"] != "inconsistent"
    rejected = gate_fit(**dict(inputs, **update), split=1)
    assert rejected == dict(status="inconsistent", conflict=[2, 0, 1])
    conflict[2][2] = .4
    assert gate_fit(**dict(inputs, **update), split=1)["status"] == "unresolved"


if __name__ == "__main__":
    run()
