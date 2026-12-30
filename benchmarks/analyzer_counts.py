"""Independent optional LP comparison for synthetic analyzer counts."""
from random import Random

from scipy.optimize import linprog

from os_photonics.analyzer_counts import compare


def check(rand):
    rows = []
    for _ in range(rand.randrange(2,9)):
        T,C = rand.randrange(50,200),rand.randrange(50,200)
        f = (T-10)/(T-10+2*(C-5))
        rows.append(dict(T=[T-2,T+2], C=[C-1,C+1], split="fit",
                         share=[f-.005,f+.005], saturated=False))
    target = dict(rows.pop(), split="holdout")
    answer = compare(source="synthetic", gain_ratio=[.5,4], dark_T=[0,18],
                     dark_C=[0,9], readings=rows+[target])
    assert answer["status"] == "not_excluded"

    # Use reciprocal coordinates 1/r, dark_T/r, dark_C, 1. Divide all
    # four by total corrected power in C-count units. With that denominator
    # fixed at one the fractional observable becomes a linear objective.
    planes = [[-1,0,0,.25],[1,0,0,-2],[-18,1,0,0],[0,0,1,-9]]
    for row in rows:
        l,h = row["share"]
        planes.extend([[-(1-l)*row["T"][1],1-l,-l,l*row["C"][0]],
                       [(1-h)*row["T"][0],h-1,h,-h*row["C"][1]]])
    for i,sign in enumerate([1,-1]):
        t,c = target["T"][i],target["C"][1-i]
        result = linprog([t*sign,-sign,0,0], planes, [0]*len(planes),
                         [[t,-1,-1,c]], [1], method="highs")
        assert result.success
        assert abs(result.fun*sign-answer["holdout"][0]["inferred_share"][i]) < 1e-9


if __name__ == "__main__":
    rand = Random(305)
    for _ in range(64):
        check(rand)
    print("64 synthetic sets, 128 LP endpoints agree within 1e-9")
