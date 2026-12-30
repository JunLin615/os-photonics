"""Design and check a signed projection distinguishing two coherent responses."""
import json
import sys
from math import fsum,isfinite
from .complex_gain import _real,_pair


def _inputs(rows,gain,error):
    if (not rows or _real(gain)<0 or _real(error)<0
            or any(not isinstance(r["group"],str) or not r["group"].strip() for r in rows)):
        raise ValueError("expected named groups and nonnegative budgets")
    for row in rows:
        for key in ("first","second"):
            item = row[key]
            _pair(item["field"])
            _pair(item["shift"])
            if _real(item["remainder"])<0:
                raise ValueError("expected nonnegative field remainder")


def assess(*,rows,gain,error,weights):
    """Allow independent complex gains by group and one real pointing per model."""
    _inputs(rows,gain,error)
    if len(weights)!=len(rows):
        raise ValueError("one weight per field pair")
    w = [complex(*_pair(z)) for z in weights]
    norm = fsum(map(abs,w))
    if not norm or not isfinite(norm):
        raise ValueError("nonzero finite projection required")

    def support(key):
        scale = {}
        center = motion = rem = 0.
        for row,v in zip(rows,w):
            g = row["group"]
            item = row[key]
            value = complex(*item["field"])
            shift = complex(*item["shift"])
            t = v/norm
            center += (t*value).real
            motion += (t*shift).real
            scale[g] = scale.get(g,0j)+t*value
            rem += abs(t)*((1+gain)*item["remainder"]+gain*abs(shift))
        width = abs(motion)+gain*fsum(map(abs,scale.values()))+rem+error
        return [center-width,center+width]

    a,b = support("first"),support("second")
    gap = max(a[0]-b[1],b[0]-a[1])
    if not isfinite(gap):
        raise ArithmeticError("nonfinite gap")
    return dict(first=a,second=b,gap=gap,status="separated" if gap>0 else "unresolved")


def design(*,rows,gain,error,phases=32):
    """Propose weights from a finite-direction relaxed Chebyshev fit, then verify."""
    import numpy as np
    from scipy.optimize import linprog
    _inputs(rows,gain,error)
    if type(phases)!=int or not 4<=phases<=128:
        raise ValueError("expected 4–128 design phases")
    groups = {g:i for i,g in enumerate(dict.fromkeys(r["group"] for r in rows))}
    n = 1+2*len(groups)
    matrix = np.zeros((len(rows),2*n),complex)
    target = np.zeros(len(rows),complex)
    for i,row in enumerate(rows):
        for side,key in enumerate(("first","second")):
            field = complex(*row[key]["field"])*(-1)**side
            target[i] += field
            matrix[i,n*side] = complex(*row[key]["shift"])*(-1)**side
            j = n*side+1+2*groups[row["group"]]
            matrix[i,j:j+2] = gain*field,gain*1j*field
    # Enclose each gain disk by a square for proposal only. The replay
    # uses the disk support, including the gain times motion cross term.
    u = np.exp(2j*np.pi*np.arange(phases)/phases)
    constraints = (matrix[:,None,:]*u[None,:,None]).real.reshape(-1,2*n)
    rhs = -(target[:,None]*u).real.ravel()
    solution = linprog(np.r_[np.zeros(2*n),1.],A_ub=np.c_[1e4*constraints,-np.ones(len(rhs))],
                       b_ub=1e4*rhs,bounds=[(-1,1)]*(2*n)+[(0,None)],method="highs-ds")
    if not solution.success:
        return dict(status="unresolved",reason=solution.message)
    weights = -solution.ineqlin.marginals.reshape(-1,phases)@u
    if not abs(weights).sum():
        return dict(status="unresolved",reason="zero projection")
    w = [[float(v.real),float(v.imag)] for v in weights]
    return dict(assess(rows=rows,gain=gain,error=error,weights=w),weights=w)


if __name__=="__main__":
    q = json.load(sys.stdin)
    json.dump((assess if "weights" in q else design)(**q),sys.stdout,allow_nan=False)
