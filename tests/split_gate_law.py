"""Whole-record permutations and duplicate gates."""
from itertools import permutations, product
from os_photonics.split_law import _matching, match_gates


def match(a, b):
    return match_gates(first=a, second=b, nominal_counts=10, split_error=0,
                       relative_error=0, dark_means=(20, 30), dark_change=0)


result = match([0, 1, 1], [1, 1, 0])
assert result["known_gap_counts"] == "10" and result["equal"]
assert result["order"][0] == 2 and all(w["equal"] for w in result["witnesses"])
assert match([0, 1, 1], [1, 0, 0])["gap_counts"] == "10"
assert match([0], [".3"])["gap_counts"] == "3"
for data in product((0, 1), repeat=9):
    matrix = [data[i:i+3] for i in (0, 3, 6)]
    possible = [p for p in permutations(range(3)) if all(row[j] == 0 for row, j in zip(matrix, p))]
    answer = _matching(matrix, 0)
    assert (answer is None) == (not possible)
    if answer is not None:
        assert tuple(answer) in possible
