"""A single unknown center translation, half-width shift and complex gain."""
from decimal import Decimal
from scipy.optimize import linprog
from flint import acb,arb,ctx
from slit_pixel_range import models,detector,receivers,np,reference,DRIVES,R,INDEX
from slit_edge_range import response,evaluate

SPAN = Decimal(".01")


def affine(target,predictions):
    for y,(corners,pad) in zip(target,predictions,strict=True):
        a,b,c,d = corners
        center = (a+b+c+d)/4
        shift = (c+d-a-b)/4
        width = (b+d-a-c)/4
        # Keep an affine function of two normalized shifts. Charge
        # the mixed term uniformly over [-1,1]^2.
        rem = pad+abs((a-b-c+d)/4)
        yield (center-y,shift,width,-arb(".001")*y,rem)


def plane(row,w):
    a,*geometry,d,e = row
    # Real part of w times the residual, with gain variation
    # (v + i*t)*.001. w need not have exactly unit modulus.
    return ((w*a).real-abs(w)*(arb(".0000999")+e),
            *((w*x).real for x in geometry),(w*d).real,-(w*d).imag)


def search(rows,objective=None,inner=False):
    """Find candidate parameters or separating weights using floating LPs."""
    coeff = np.array([[complex(z) for z in (*r[:-1],1j*r[-2])] for r in rows])*1e4
    size = coeff.shape[1]-1
    limits = np.array([.999+(-1 if inner else 1)*1e4*float(row[-1]) for row in rows])
    if inner:
        limits -= 1e-6
    cuts = [(k,w) for k in range(len(rows)) for w in (1,-1,1j,-1j)]
    for iteration in range(20):
        directions = np.array([w for k,w in cuts])
        ids = [k for k,w in cuts]
        values = (directions[:,None]*coeff[ids]).real
        matrix = values[:,1:]
        rhs = limits[ids]-values[:,0]
        if objective is None:
            matrix = np.column_stack((matrix,-np.ones(len(cuts))))
        cost = [0]*size+[1] if objective is None else [-v for v in objective]+[0,0]
        bounds = [(-1,1)]*size+([(None,None)] if objective is None else [])
        fit = linprog(cost,A_ub=matrix,b_ub=rhs,bounds=bounds,
                      options=dict(primal_feasibility_tolerance=1e-9,
                                   dual_feasibility_tolerance=1e-9))
        if not fit.success:
            raise ArithmeticError(fit.message)
        x = fit.x[:size]
        residual = coeff@np.r_[1,x]
        gaps = abs(residual)-limits-(fit.x[size] if objective is None else 0)
        if iteration==19 or max(gaps)<2e-9:
            break
        cuts.extend((k,np.conj(z)/abs(z)) for k,z in enumerate(residual) if gaps[k]>2e-9)
    # Undo the 1e4 row scaling when combining with an unscaled objective.
    active = [(k,acb(float(w.real),float(w.imag)),arb(float(-v))*10000)
              for (k,w),v in zip(cuts,fit.ineqlin.marginals,strict=True) if v<0]
    return x,active


def verify(rows,active,objective=None):
    """Rebuild a nonnegative combination in balls, ignoring solver status."""
    total = [arb(0)]*len(rows[0])
    scale = arb(0)
    for k,w,t in active:
        if not t>=0:
            raise ValueError("negative separating weight")
        total = [v+t*z for v,z in zip(total,plane(rows[k],w),strict=True)]
        scale += t*abs(w)
    a,*geometry,d,e = total
    disk = abs(acb(d,e))
    if objective is None:
        # A positive bound rules out all settings even at the best gain.
        if not scale>0:
            raise ArithmeticError("empty separating combination")
        return (a-sum(map(abs,geometry))-disk)/scale
    return (sum(abs(b-c) for b,c in zip(geometry,objective,strict=True))+disk-a)*arb(".01")


def witness(x,data,target,angles,weights):
    shift,width = [SPAN*Decimal(str(v)) for v in x[:2]]
    gain = 1+arb(".001")*acb(*map(str,x[2:]))
    assert abs(gain-1)<=arb(".001") and max(abs(shift),abs(width))<=SPAN
    values = [points[0] for points,_ in receivers(data,angles,weights,0,shift,width)]
    errors = [abs(gain*y-z).upper() for y,z in zip(target,values,strict=True)]
    assert len(errors)==72 and all(e<=arb(".0000999") for e in errors)
    u,w = np.polynomial.legendre.leggauss(24)
    bins = np.array([-.75,-.25,.25,.75])[:,None]+u/4
    t = np.array(angles)[:,None,None]+float(shift)+(.5+float(width))*bins
    means = []
    for drive in DRIVES:
        raw = reference(532,float(R),0,counter=drive,order=16,angles_deg=t.ravel(),
                        mean=complex(*map(float,INDEX)))
        field = raw["amplitude"].reshape(len(angles),4,len(u),2)
        means.extend(np.einsum("ijuk,ikj,u->ik",field,weights,(1+.35j*u)*w/2).ravel())
    gaps = [abs(y-acb(float(z.real),float(z.imag))).upper() for y,z in zip(values,means,strict=True)]
    assert all(e<arb("1e-9") for e in gaps)
    print("witness_deg",shift,width,"gain",gain.str(24),"max",max(map(float,errors)),
          "DOP853",max(map(float,gaps)))


def record(active):
    # Preserve the binary LP directions and weights for independent replay.
    return [(k,float(w.real).hex(),float(w.imag).hex(),float(t/10000).hex()) for k,w,t in active]


def controls():
    # x <= 9.99e-5, with x in units of .01 degree.
    row = (acb(0),acb(1),acb(0),acb(0),arb(0))
    assert abs(verify([row],[(0,acb(1),arb(1))],(1,0))-arb(".000000999"))<arb("1e-50")
    # Fixed residual .001, less .0000999 and the .0005 disk support.
    row = (acb(".001"),acb(0),acb(0),acb(".0003",".0004"),arb(0))
    assert abs(verify([row],[(0,acb(2),arb(3))])-arb(".0004001"))<arb("1e-50")


def study():
    data,source = models(False),models(True)
    angles,weights = detector()
    original = 1+arb(".000008")*acb(0,"1.1").exp()
    target = [points[0]/original for points,_ in receivers(source,angles,weights,0)]
    rows = list(affine(target,receivers(data,angles,weights,SPAN)))
    ring = {(i,j):response(m,j)[0][0] for i,m in enumerate(source) for j in (0,1)}
    frozen = acb("1.0004794816691236",".0003519056592650652")
    annular = evaluate(data,ring,Decimal(".001"),frozen)
    print("annular",annular)
    assert annular[2]
    for objective in ((1,0),(-1,0),(0,1),(0,-1)):
        _,active = search(rows,objective)
        bound = verify(rows,active,objective)
        print("direction",objective,"upper_deg",bound,"rows",record(active))
        x,_ = search(rows,objective,True)
        witness(x,data,target,angles,weights)
    # Two visible parameters, two edge cosines for each pole, one gain.
    zeros = (acb(0),acb(0))
    for delta in ("0",".001",".01"):
        joint = [(a,b,c,*zeros,*zeros,d,e) for a,b,c,d,e in rows]
        for (i,j),y in ring.items():
            a,b,c,d,e = next(affine([y],[response(data[i],j,delta)]))
            edges = (*zeros,b,c) if j else (b,c,*zeros)
            joint.append((a,*zeros,*edges,d,e))
        _,active = search(joint)
        excess = verify(joint,active)
        print("shared",delta,excess,"excluded" if excess>0 else "unresolved",
              record(active))


if __name__=="__main__":
    with ctx.workprec(224):
        controls()
        study()
