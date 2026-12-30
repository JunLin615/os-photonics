"""Continuous shifts and width errors on the frozen #1399 visible receiver."""
from decimal import Decimal
from itertools import product
from flint import acb,arb,ctx
from os_photonics.slit_edge_range import pixel
from os_photonics.utilities import guide
from slit_edge_range import models,assess,R,INDEX
from slit_edge_witness import np,DRIVES
from slit_visible_witness import profile,reference


def detector():
    angles = [row["angle_deg"] for row in guide("slit_visible")["example"]["scans"][0]["readings"]]
    j,k = np.indices((len(angles),2))
    _,actual = profile(angles)
    weights = actual[:,None,:]*(1+.002*np.cos(.51*j+.77*k))[:,:,None]*np.exp(
        .003j*np.sin(.87*j+.42*k))[:,:,None]
    return angles,weights


def receivers(data,angles,weights,delta,shift=0,width=0):
    for m in data:
        for angle,row in zip(angles,weights,strict=True):
            for channel,w in zip(("S1","S2"),row,strict=True):
                yield pixel(m,channel=channel,center_deg=str(Decimal(str(angle))+shift),
                            half_deg=str(Decimal(".5")+width),center_error_deg=str(delta),
                            half_error_deg=str(delta),slope=(0,".35"),
                            weights=[(str(z.real),str(z.imag)) for z in w])


def crosscheck(data,angles,weights,graded):
    r,n = (142.08,1.5+.01j) if graded else (float(R),complex(*map(float,INDEX)))
    u,w = np.polynomial.legendre.leggauss(24)
    bins = np.array([-.75,-.25,.25,.75])[:,None]+u/4
    errors = []
    delta = Decimal(".001")
    for a,b in product((-delta,0,delta),repeat=2):
        t = np.array(angles)[:,None,None]+float(a)+(.5+float(b))*bins
        means = []
        for drive in DRIVES:
            ref = reference(532,r,.001 if graded else 0,counter=drive,order=16,
                            angles_deg=t.ravel(),mean=n)
            field = ref["amplitude"].reshape(len(angles),4,len(u),2)
            means.extend(np.einsum("ijuk,ikj,u->ik",field,weights,(1+.35j*u)*w/2).ravel())
        for (corners,_),y in zip(receivers(data,angles,weights,0,a,b),means,strict=True):
            errors.append(abs(corners[0]-acb(float(y.real),float(y.imag))).upper())
    print("graded",graded,len(errors),max(map(float,errors)))
    assert len(errors)==648 and all(e<arb("1e-9") for e in errors)


def sweep(data,source,angles,weights,fixed):
    original = 1+arb(".000008")*acb(0,"1.1").exp()
    target = [z[0]/original for z,_ in receivers(source,angles,weights,0)]
    cache = {}
    def trial(delta):
        if delta not in cache:
            predictions = receivers(data,angles,weights,delta)
            rows = [(y,z,pad) for y,(points,pad) in zip(target,predictions,strict=True)
                    for z in points]
            status,gain,covered = assess(rows,fixed)
            failed = [k for k,(y,z,_) in enumerate(rows) if abs(fixed*y-z)>arb(".0000999")]
            state = "excluded" if failed else "covered" if covered else "unresolved"
            assert not (failed and covered)
            cache[delta] = (status,gain,state,failed[:1])
        return cache[delta]
    for d in ("0",".0001",".001",".01"):
        print(d,trial(Decimal(d)))
    for index,label in ((2,"fixed"),(0,"variable")):
        if trial(Decimal(".01"))[index]=="covered":
            continue
        for mode in ("covered","excluded"):
            lo,hi = Decimal(0),Decimal(".01")
            for _ in range(12):
                mid = (lo+hi)/2
                status = trial(mid)[index]
                if (status=="covered" if mode=="covered" else status!="excluded"):
                    lo = mid
                else:
                    hi = mid
            edge = lo if mode=="covered" else hi
            print(label,mode,edge,trial(edge))


if __name__=="__main__":
    with ctx.workprec(224):
        angles,weights = detector()
        data,source = models(False),models(True)
        crosscheck(data,angles,weights,False)
        crosscheck(source,angles,weights,True)
        sweep(data,source,angles,weights,acb("1.000499857554043",".0003994622701961923"))
        print("uniform")
        uniform = models(False,control=True)
        sweep(uniform,uniform,angles,weights,1+arb(".000008")*acb(0,"1.1").exp())
