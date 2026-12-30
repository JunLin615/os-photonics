"""One gain covering all annular edge errors, holding the #1399 specimen fixed."""
from itertools import product
from decimal import Decimal
from flint import arb,acb,ctx
from os_photonics.radial_enclosure import enclose
from os_photonics.slit_edge_range import envelope
from os_photonics.slit_fixed_gain import check
from slit_edge_witness import fields,np

R = "142.09999999980002"
INDEX = ("1.500011353667883",".010032754932892525")
Z = (".00015706078247768152",".999879987664475")
DRIVES = [Z,tuple("-"+x for x in Z),(".6",".3"),("-.4","-.6")]


def models(graded,control=False):
    core,edge = (("1.49946875",".01"),("1.50046875",".01")) if graded else (INDEX,INDEX)
    if control:
        core = edge = ("1.5",".01")
    return [enclose(radius_nm="142.08" if graded or control else R,wavelength_nm=532,
                    core=core,edge=edge,counter=z,irradiance_W_m2=1000,
                    order=10,steps=20,degree=64,bits=224) for z in DRIVES]


def response(model,j,delta="0",limits=(4,10)):
    return envelope(model,limits_deg=limits,errors_deg=[delta]*2,sign=(-1)**j,
                    linear=(".35",".12") if not j else ("-.35","-.12"),quadratic=(0,".11"))


def decimal_point(z):
    pt = [float(z.real.mid()),float(z.imag.mid())]
    diff = abs(z-acb(*map(str,pt)))
    if not diff<arb("1e-12"):
        raise ArithmeticError("corner or target uncertainty exceeds guard")
    return pt


def evaluate(models,target,delta,fixed):
    rows = []
    for i,model in enumerate(models):
        for j in (0,1):
            corners,pad = response(model,j,str(delta))
            rows.extend((target[i,j],z,pad) for z in corners)
    return assess(rows,fixed)


def assess(rows,fixed):
    # The outer disk adds 1e-12 for the corner and 1.001e-12 for
    # the uncertain target after gain. Round these up to 3e-12 total.
    budget = arb(".0000999")
    def test(limit):
        disks = [dict(measured=decimal_point(y),model=decimal_point(z),error=limit)
                 for y,z,_ in rows]
        return check(source="synthetic",radius=.001,readings=disks)
    outer = test(.000099900003)
    def covers(gain):
        return (abs(gain-1)<=arb(".001") and
                all(abs(gain*y-z)+pad<=budget for y,z,pad in rows))
    if outer["status"]=="excluded":
        conflict = outer["conflict"]
        if len(conflict)==2 and min(conflict)>=0:
            (a,x,_),(b,y,_) = [rows[k] for k in conflict]
            excess = abs(b*x-a*y)-budget*(abs(a)+abs(b))
            return "excluded",(conflict,excess),False
        return "excluded",conflict,False
    pad = max(float(p) for _,_,p in rows)
    trial = test(.00009989999-pad)
    if trial["status"]=="compatible":
        gain = trial["approximate_gain"]
        if covers(acb(*map(str,gain))):
            return "covered",gain,covers(fixed)
    return "unresolved",None,covers(fixed)


def sweep(data,target,fixed):
    for delta in ("0",".001",".01"):
        print(delta,evaluate(data,target,Decimal(delta),fixed))
    if evaluate(data,target,Decimal(".01"),fixed)[0]=="covered":
        return
    for mode in ("covered","excluded"):
        lo,hi = Decimal(0),Decimal(".01")
        for _ in range(12):
            mid = (lo+hi)/2
            trial = evaluate(data,target,mid,fixed)
            if (trial[0]=="covered" if mode=="covered" else trial[0]!="excluded"):
                lo = mid
            else:
                hi = mid
        edge = lo if mode=="covered" else hi
        print(mode,edge,evaluate(data,target,edge,fixed))


def crosscheck(data):
    for delta in (Decimal(".001"),Decimal(".01")):
        limits = [[str(4+x*delta),str(10+y*delta)] for x,y in product((-1,0,1),repeat=2)]
        grid = np.array([[v,v] for v in limits],float)
        ode = fields(float(R),complex(*map(float,INDEX)),grid,24,True)
        errors = []
        for (k,i,j),z in np.ndenumerate(ode):
            ball = response(data[i],j,limits=limits[k])[0][0]
            errors.append(abs(ball-acb(float(z.real),float(z.imag))).upper())
        assert all(e<arb("1e-9") for e in errors)
        print("independent",delta,len(errors),max(map(float,errors)))


if __name__=="__main__":
    with ctx.workprec(224):
        data = models(False)
        crosscheck(data)
        for graded in (True,False):
            if not graded:
                data = models(False,control=True)
            source = models(True) if graded else data
            target = {(i,j):response(m,j)[0][0] for i,m in enumerate(source) for j in (0,1)}
            fixed = acb("1.0004794816691236",".0003519056592650652") if graded else acb(1)
            print("graded",graded)
            sweep(data,target,fixed)
