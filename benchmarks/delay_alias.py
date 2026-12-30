"""Compare exact alias projection to line intersections. #7 8238096661."""
from fractions import Fraction as F
from itertools import product, combinations
import json
from os_photonics.delay_alias import solve


def independent(x, y, r):
    # Brute-force lifts and polygon vertices in (ps, turns).
    # For |delay| <= 5 ps and |frequency offset| <= 2 THz,
    # the first reading and wrapped phases imply |lift| <= 11.
    for n in product(range(-11,12), repeat=len(x)-1):
        lifts = [0,*n]
        centers = [p+k for p,k in zip(y,lifts)]
        # Reject a branch if the first and last frequency alone rule
        # out agreement with any intermediate phase at their linear interpolation.
        if any(abs(p-centers[0]-(centers[-1]-centers[0])*f/2)>2*r
               for p,f in zip(centers,x)):
            continue
        lines = [(a,f) for p,f in zip(centers,x) for a in (p-r,p+r)]
        points = {F(-5),F(5)}
        points.update((a-b)/(f-g) for (a,f),(b,g) in combinations(lines,2) if f!=g)
        valid = []
        for t in points:
            if abs(t)<=5:
                offsets = [p-f*t for p,f in zip(centers,x)]
                if max(offsets)-min(offsets)<=2*r:
                    valid.append(t)
        if valid:
            yield tuple(lifts), (min(valid),max(valid))


def study():
    for truth, held in product(map(F,["-3.4","-.5","0","1.7","4.9"]), (False, True)):
        x = list(map(F,["0",".37","1","2"] if held else ["0","1","2"]))
        y = [(F(".49")+f*truth+F(".5"))%1-F(".5") for f in x]
        r = F(".002")
        report = solve(frequency_Hz=[(193+f)*10**12 for f in x],phase_turns=y,
                       radius_turns=[r]*len(x),delay_s=[-5e-12,5e-12],budget=1000)
        found = {}
        for b in report["branches"]:
            t = F(b["witness_s"])*10**12
            offset = F(b["phase_at_first_turns"])
            assert all(abs(p+n-offset-f*t)<=r for p,n,f in zip(y,b["turns"],x))
            found[tuple(b["turns"])] = tuple(F(s)*10**12 for s in b["delay_s"])
        assert found == dict(independent(x,y,r))
        assert any(a<=truth<=b for a,b in found.values())
        yield dict(truth_ps=str(truth),held=held,count=len(found),**report)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row),flush=True)
