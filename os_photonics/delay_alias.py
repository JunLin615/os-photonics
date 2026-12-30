"""All affine delay aliases of wrapped phase intervals at fixed reference planes."""
from fractions import Fraction as F
from math import ceil, floor


def solve(*, frequency_Hz, phase_turns, radius_turns, delay_s, budget):
    """One unknown phase intercept. Inputs use exact decimal or rational turns."""
    if (type(budget) is not int or budget < 1 or len(frequency_Hz) < 2
            or len(phase_turns) != len(frequency_Hz) or len(radius_turns) != len(phase_turns)):
        raise ValueError("need a positive branch budget and at least two phase readings")
    low, high = [F(str(x)) for x in delay_s]
    if low > high:
        raise ValueError("reversed delay interval")
    samples = []
    for frequency, phase, radius in zip(frequency_Hz, phase_turns, radius_turns):
        f, p, r = (F(str(x)) for x in (frequency, phase, radius))
        if f <= 0 or (samples and f <= samples[-1][0]) or not 0 <= r < F(1,2):
            raise ValueError("increase positive frequencies and supply radii below half a turn")
        samples.append((f,p-r,p+r))

    # Fix the first winding to zero. For fixed delay the admissible
    # intercepts are intervals. Pairwise intersection suffices in 1D.
    f0, a0, b0 = samples[0]
    states = [(low, high, [0])]
    tested = 0
    for f,a,b in samples[1:]:
        following = []
        for left,right,turns in states:
            first = ceil(a0+left*(f-f0)-b)
            last = floor(b0+right*(f-f0)-a)
            for n in range(first,last+1):
                if tested >= budget:
                    return dict(status="unresolved", tested=tested, branches=None)
                tested += 1
                lo,hi = left,right
                for (prev,x,y),k in zip(samples,turns):
                    lo = max(lo,(a+n-y-k)/(f-prev))
                    hi = min(hi,(b+n-x-k)/(f-prev))
                    if lo > hi:
                        break
                else:
                    following.append((lo,hi,turns+[n]))
        states = following
        if not states:
            break

    branches = []
    for lo,hi,turns in states:
        t = (lo+hi)/2
        phase = max(a+n-(f-f0)*t for (f,a,b),n in zip(samples,turns))
        branches.append(dict(delay_s=[str(lo),str(hi)], turns=turns,
                             witness_s=str(t), phase_at_first_turns=str(phase)))
    return dict(status="compatible" if branches else "excluded", tested=tested, branches=branches)


if __name__ == "__main__":
    import json
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
