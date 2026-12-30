"""Shifted tent witnesses at the edge of the last quarter."""
from os_photonics.guided_gate_floor import gate_bounds
from os_photonics.guided_gate_rounding import expanded
from fractions import Fraction as F


def run():
    for j in (.125, .25, .625):
        case = dict(readings=[[-1.25, 1., j, 2.5, 0.], [-.25, 1., j, 3.25, 0.]],
                    gain=[1., 1.], offset_W=[0., 0.], slew_W_s=1., rounds=1, step_s=.25)
        older = gate_bounds(**case, signed="joint")
        new = gate_bounds(**case, signed="ordered")
        assert new["lower_W"][0] >= older["lower_W"][0]
        if j <= .25:
            # Move both gates and the tent left by j. At the
            # unchanged endpoint the descending power is exactly 3-j.
            assert new["ordered_candidates"] == 1 and new["lower_W"][0] == 3-j
        else:
            assert not new["ordered_candidates"] and new["lower_W"] == older["lower_W"]
        outer = expanded(case, center_ns=500, width_ns=500, reading_uW=500, shift="center")
        assert outer[0][1] == 1 and outer[0][2] >= F(j)+F(500, 10**9)
        assert outer[0][4] >= F(500, 10**6)+F(125, 10**9)


if __name__ == "__main__":
    run()
