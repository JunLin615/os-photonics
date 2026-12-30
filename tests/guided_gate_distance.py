"""Unequal exposures, exact contact, and strict slopes beyond affine fits."""
from fractions import Fraction as F
from math import nextafter, inf
from os_photonics.guided_gate_floor import gate_bounds, pair_conflict
from os_photonics.guided_trace_csv import HEADER, example, parse, evaluate


def run():
    # P(t)=|t-.5| on [-1,1] and [-.25,.75] has exact means
    # .625 and .3125 W. The triangle estimate allows .5 W gap.
    case = dict(readings=[[0., 2., 0., .625, 0.], [.25, 1., 0., .3125, 0.]],
                gain=[1., 1.], offset_W=[0., 0.], slew_W_s=1., rounds=1, step_s=.25)
    assert gate_bounds(**case)["status"] == "unresolved"
    case["readings"][0][3] = nextafter(.625, inf)
    assert gate_bounds(**case)["status"] == "inconsistent"
    case = example()
    case["settings"].update(gain=[1., 1.], offset_W=[0., 0.], slew_W_s=1000.)
    for sign in (-1, 1):
        for ns in (10000, 9999, 0):
            gates = [f"{t},{w},{ns},{800000+sign*(t+d)},0" for t, w, d in
                     ((-100000, 3000, -10000), (0, 2000, -5000), (100000, 5000, 10000))]
            data = HEADER+"\n"+"\n".join(gates)
            rows = parse(data)
            conflict = pair_conflict(rows, F(1000))
            report = evaluate(**dict(case, gates_csv=data))
            if ns == 10000:
                assert conflict is None and report["status"] != "inconsistent"
            else:
                assert conflict and report["status"] == "inconsistent"
                assert report["limit_s"] is None
            if ns == 9999:
                x, w, j, y, _ = rows[0]
                z, v, k, r, _ = rows[2]
                assert abs(y-r) <= 1000*(abs(x-z)+j+k+abs(w-v)/4)
                assert abs(y-r)-1000*(abs(x-z)+j+k) == F(2, 10**6)


if __name__ == "__main__":
    run()
