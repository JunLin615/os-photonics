"""Exact gap, unequal weights, repeated gates, and an interior CDF crossing."""
from fractions import Fraction as F
from os_photonics.guided_gate_contrast import check, contrast
from os_photonics.guided_gate_floor import pair_conflict
from os_photonics.guided_trace_csv import HEADER, parse


def run():
    exact = HEADER+"\n-1000000000,250000000,0,1000000,0\n0,2000000000,0,1500000,0" \
                   +"\n1000000000,250000000,0,1000000,0"
    for delta in (0, 1):
        rows = parse(exact.replace("1500000", str(1500000+delta)))
        assert pair_conflict(rows, F(1)) is None
        for vector in ([1, -2, 1], [-1, 2, -1]):
            report = check(rows, vector, F(1))
            assert report["cost_s"] == "1"
            assert F(report["excess_W"]) == F(delta, 500000)
            assert report["status"] == ("inconsistent" if delta else "unresolved")
    # Time reversal of a unit ramp under unequal weights.
    for sign in (-1, 1):
        data = [[sign*x, .25, 0., x+2., 0.] for x in (-1, 0, 1)]
        args = dict(readings=data, gain=[1., 1.], offset_W=[-1., 1.], slew_W_s=1.)
        assert contrast(**args, weights=[1, 2, -3])["excess_W"] == "0"
        data.append(data[-1])
        assert contrast(**args, weights=[0, 0, 1, -1])["cost_s"] == "0"
    # Nested gates, same result as the exact pairwise distance.
    args["readings"] = [[0., 2., 0., .625, 0.], [.25, 1., 0., .3125, 0.]]
    assert contrast(**args, weights=[1, -1])["cost_s"] == "5/16"
    for weights in ([0, 0], [1], [True, -1], [1, 1]):
        try:
            contrast(**args, weights=weights)
        except ValueError:
            continue
        raise AssertionError(weights)


if __name__ == "__main__":
    run()
