"""Interior shifts versus disjoint corners, plus excess jitter."""
from fractions import Fraction as F
from os_photonics.guided_gate_signed import signed_cost, corners
from os_photonics.guided_gate_floor import gate_bounds


def run():
    for sign in (-1, 1):
        pos = (F(sign), F(1), F(1, 4))
        neg = (F(-sign), F(2), F(1, 4))
        ends, away, dp, dn = corners(pos, neg)
        assert dp == dn == 0
        for a in (F(1, 4), F(1, 2), F(1), F(2), F(4)):
            for step in range(-5, 6):
                lo, hi = F(step, 3), F(step+1, 3)
                upper = max(signed_cost(end, away, (lo, hi), a) for end in ends)
                for i in range(-4, 5):
                    for k in range(-4, 5):
                        p, n = (pos[0]+F(i, 16), 1), (neg[0]+F(k, 16), 2)
                        assert signed_cost(p, n, (lo, hi), a) <= upper
        _, _, dp, dn = corners(pos, (*neg[:2], F(1, 2)))
        assert dp == 0 and dn == F(1, 4)
    case = dict(readings=[[-1.25, 1., .1, 2.5, 0.], [-.25, 1., .1, 3.25, 0.]],
                gain=[1., 1.], offset_W=[0., 0.], slew_W_s=1., rounds=1, step_s=.25)
    assert gate_bounds(**case, signed="corners")["lower_W"] >= gate_bounds(
        **case, signed="continuous")["lower_W"]


if __name__ == "__main__":
    run()
