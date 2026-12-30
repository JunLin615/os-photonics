"""Reflection Mueller response in a registered p/s frame."""
from math import asin, atan2, cos, degrees, radians, sin, fsum, hypot, isfinite

from . import solve


def rotate(matrix,angle_deg):
    """Same passive in-plane axis rotation at input and reflected output."""
    if (len(matrix)!=4 or any(len(row)!=4 or any(type(v) not in (int,float)
            or not isfinite(v) for v in row) for row in matrix) or not isfinite(angle_deg)):
        raise ValueError("expected full real Mueller matrix and finite frame angle")
    a = radians(2*angle_deg)
    c,s = cos(a),sin(a)
    def apply(row):
        i,q,u,v = row
        return [i,c*q+s*u,-s*q+c*u,v]
    rows = [apply(row) for row in matrix]
    return [list(row) for row in zip(*(apply(col) for col in zip(*rows)))]


def registered_norm(*, matrix, matrix_error, reference_qu, reference_error,
                    source, segments=128):
    """Cross-block norm enclosure with a common reference-axis calibration."""
    q,u = reference_qu
    if (not isinstance(source,str) or not source.strip() or
            not all(type(v) in (int,float) and isfinite(v)
                    for v in (matrix_error,reference_error,q,u)) or
            min(matrix_error,reference_error)<0 or type(segments)!=int or not 1<=segments<=4096):
        raise ValueError("supply absolute norm bounds, reference pair and provenance")
    measured = rotate(matrix,0.)
    if abs(measured[0][0]-1)>1e-10:
        raise ValueError("require M11-normalized matrix")
    def block(m):
        return [m[i][j] for i in range(4) for j in range(4) if (i<2)!=(j<2)]
    out = dict(source=source,apparent_norm=hypot(*block(measured)))
    magnitude = hypot(q,u)
    if magnitude<=reference_error:
        return dict(out,status="unresolved")
    # Unknown diattenuation sign is harmless: rotations differing by
    # 90 degrees preserve the norm of the cross blocks.
    center = .5*atan2(-u,q)
    width = .5*asin(reference_error/magnitude)
    step = 2*width/segments
    size = hypot(*(v for row in measured for v in row))
    interpolation = 2*size*step**2
    def point(t):
        return block(rotate(measured,-degrees(t)))
    prev = point(center-width)
    low = high = hypot(*prev)
    for i in range(1,segments+1):
        curr = point(center-width+i*step)
        direction = [b-a for a,b in zip(prev,curr)]
        length2 = sum(x*x for x in direction)
        if length2:
            t = min(1.,max(0.,-sum(x*y for x,y in zip(prev,direction))/length2))
            low = min(low,hypot(*(v+t*d for v,d in zip(prev,direction))))
        high = max(high,hypot(*curr))
        prev = curr
    error = matrix_error+interpolation+1e-13*size
    return dict(out,status="bounded",segments=segments,
                offset_deg_mod90=degrees(center)%90,half_width_deg=degrees(width),
                interpolation_bound=interpolation,range=[max(0.,low-error),high+error])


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
    data = json.load(sys.stdin)
    result = registered_norm(**data) if 'matrix' in data else average(**data)
    print(json.dumps(result,allow_nan=False))
