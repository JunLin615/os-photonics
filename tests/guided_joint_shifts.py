"""A strictly interior worst shift and continuous-weight sample checks."""
from fractions import Fraction as F
from os_photonics.guided_gate_signed import optimal, joint_floor


def run():
    for sign in (-1, 1):
        lo, hi = sorted((sign*F(1, 8), sign*F(3, 8)))
        # r=1/4 minimizes the optimized lower limit for a far target.
        answer = joint_floor(2*sign, lo, hi, F(1), sign, F(0), F(3), F(1))
        assert answer == F(3, 2)
        for end in (lo, hi):
            assert optimal(2*sign, end, F(1), sign, sign*end, F(3), F(1)) > answer
        for tick in range(-12, 25):
            t = sign*F(tick, 12)
            for anchor in (-1, 0, 1, 2, 3):
                origin = sign*F(anchor, 8)
                answer = joint_floor(t, lo, hi, F(1), sign, origin, F(3), F(1))
                for j in range(33):
                    x = lo+(hi-lo)*j/32
                    r = max(F(0), sign*(x-origin))
                    check = optimal(t, x, F(1), sign, r, F(3), F(1))
                    assert check+F(1, 2**62) >= answer


if __name__ == "__main__":
    run()
