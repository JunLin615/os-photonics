"""A tent profile forces a tight lower bound on its final quarter."""
from math import isclose
from os_photonics.guided_gate_floor import gate_bounds


def run():
    # Shift u to u-.75. On [-1, .5] use P(u)=3+u and descend
    # with slope -1 thereafter. Means on adjacent unit gates
    # are 2.5 and 3.25 W. The minimum on [.75,1] is 3 W.
    for jitter, expected in ((0., 3.), (.1, 2.75+.375-.5+1/3-.2)):
        case = dict(readings=[[-1.25, 1., jitter, 2.5, 0.], [-.25, 1., jitter, 3.25, 0.]],
                    gain=[1., 1.], offset_W=[0., 0.], slew_W_s=1., rounds=1, step_s=.25)
        single = gate_bounds(**case)
        signed = gate_bounds(**case, signed=True)
        assert isclose(single["lower_W"][0], 2.75-jitter)
        assert isclose(signed["lower_W"][0], expected)
        assert signed["pair_candidates"] > 0
        best = gate_bounds(**case, signed="continuous")
        assert isclose(best["lower_W"][0], 2.75-jitter+(1-(.25+2*jitter)**.5)**2)
        assert best["lower_W"][0] >= signed["lower_W"][0]
        # Common gain and offset commute with the signed combination.
        case.update(gain=[2., 2.], offset_W=[.5, .5])
        for gate in case["readings"]:
            gate[3] = 2*gate[3]+.5
        assert gate_bounds(**case, signed=True)["lower_W"] == signed["lower_W"]
    # A ramp with saturated slew has penalty zero. At the end
    # of the second exposure the point can exceed its gate mean.
    case = dict(readings=[[-1.375, 1., 0., 2.5, 0.], [-.375, 1., 0., 3.5, 0.]],
                gain=[1., 1.], offset_W=[0., 0.], slew_W_s=1., rounds=1, step_s=.125)
    assert gate_bounds(**case, signed="continuous")["lower_W"] == [3.875]


if __name__ == "__main__":
    run()
