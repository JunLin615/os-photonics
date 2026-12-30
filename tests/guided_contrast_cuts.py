"""Test exact supporting inequalities on distinct and overlapping gates."""
from fractions import Fraction as F
from importlib.util import find_spec
from os_photonics.guided_contrast_cuts import _support, separate
from os_photonics.guided_gate_contrast import check
from os_photonics.guided_trace_csv import HEADER, parse


def run():
    data = HEADER+"\n-1000000000,250000000,0,1500000,0\n0,2000000000,0,1375000,0\n1000000000,375000000,0,500000,0"
    rows = parse(data)
    for vector in ([1, -4, 3], [-1, 2, -1], [0, 1, -1], [-4, 3, 1]):
        support = _support(rows, vector)
        for i in range(-5, 6):
            for j in range(-5, 6):
                if i or j:
                    candidate = [i, j, -i-j]
                    lower = sum(a*b for a, b in zip(candidate, support))
                    assert lower <= F(check(rows, candidate, F(1))["cost_s"])
    tight = separate(rows, F(1))
    shifted = parse(data.replace("1375000", "1375001"))
    result = separate(shifted, F(1))
    if any(find_spec(name) is None for name in ("numpy", "scipy")):
        assert tight["status"] == result["status"] == "missing_dependency"
        return
    assert tight["status"] == "unresolved"
    assert result["status"] == "inconsistent"
    assert result["verified"] == check(shifted, result["verified"]["weights"], F(1))


if __name__ == "__main__":
    run()
