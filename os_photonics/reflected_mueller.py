"""Reflection Mueller response in a registered p/s frame."""
from math import fsum, hypot, isfinite

from . import solve


def average(*, samples, source, reflected_p, minimum_return, run=solve):
    """Weight incoherent specimen regions or rays before normalization."""
    if (not isinstance(source,str) or not source.strip() or not 1<=len(samples)<=256 or
            reflected_p not in ("tangential","reversed") or
            type(minimum_return) not in (int,float) or not 0<=minimum_return<=1):
        raise ValueError("supply source, basis, return floor and samples")
    weights = [row["weight"] for row in samples]
    if not all(type(w) in (int,float) and w>0 and isfinite(w) for w in weights):
        raise ValueError("need positive incident weights")
    mass = fsum(weights)
    weights = [w/mass for w in weights]
    # Unit unpolarized input and positive Q, U, V states, one watt each.
    states = [[1,int(i==1),int(i==2),int(i==3)] for i in range(4)]
    results = iter(run([dict(row["stack"],task="stokes",stokes_W=s)
                        for row in samples for s in states]))
    outputs,returns = [],[]
    for w in weights:
        block = [next(results)["result"]["reflected_W"] for _ in states]
        returns.append(w*block[0][0])
        outputs.append(block)
    def entry(i,j):
        value = fsum(w*(b[j][i]-(b[0][i] if j else 0.)) for w,b in zip(weights,outputs))
        return -value if reflected_p=="reversed" and i>=2 else value
    matrix = [[entry(i,j) for j in range(4)] for i in range(4)]
    total = matrix[0][0]
    report = dict(source=source,reflected_p=reflected_p,minimum_return=minimum_return,
                  matrix=matrix,incident_weights=weights,return_contributions=returns)
    if total<=minimum_return:
        return dict(report,status="unresolved")
    m = [[v/total for v in row] for row in matrix]
    six = [m[0][1],m[1][0],m[2][2],m[3][3],m[2][3],m[3][2]]
    norm = hypot(*(m[i][j] for i in range(4) for j in range(4) if (i<2)!=(j<2)))
    return dict(report,status="normalized",normalized=m,elements=six,
                cross_block_norm=norm,cross_power_fraction=(1-m[1][1])/2,
                return_weights=[w/total for w in returns])


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(average(**json.load(sys.stdin)),allow_nan=False))
