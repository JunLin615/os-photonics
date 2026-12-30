"""Recheck one frozen sphere, its drives and raw means at moving annulus edges."""
from itertools import product
from slit_annular_witness import audit,annulus,gradient,reference,predict
from slit_shared_detector import point,check
from slit_detector_split import groups,linked
from slit_visible_joint import run,np,BEAMS,DRIVES,raw,counts
from os_photonics.slit_counter import cycle


def corners(delta):
    offsets = (-delta,delta) if delta else (0.,)
    return np.array([np.array(v).reshape(2,2)+[4.,10.] for v in product(offsets,repeat=4)])


def fields(r,n,edges,size,ode):
    u,w = np.polynomial.legendre.leggauss(size)
    a,b = np.moveaxis(np.cos(np.deg2rad(edges)),-1,0)
    mu = ((a+b)[...,None]+(a-b)[...,None]*u)/2
    angles = np.rad2deg(np.arccos(mu*np.array([1,-1])[:,None])).reshape(-1,size)
    response = np.array([1+gradient(j)*u+.11j*(3*u*u-1)/2 for j in (0,1)])
    weights = np.tile(response*w/2,(len(edges),1))
    result = []
    for q in DRIVES:
        if ode:
            y = reference(532,r,0,counter=q,mean=n,order=16,angles_deg=angles.ravel())
            v = (y["amplitude"][:,0].reshape(angles.shape)*weights).sum(axis=1)
        else:
            v = predict(532,r,n,12,angles,[q]*len(angles),weights,normalize=False)
        result.append(v.reshape(-1,2))
    return np.stack(result,axis=1)


def forces(r,n,g):
    for q in DRIVES:
        pair = []
        for radius,index,slope in ((142.08,1.5+.01j,g),(r,n,0)):
            low,high = [reference(532,radius,slope,counter=q,order=m,mean=index)["force"]
                        for m in (14,16)]
            direction = int(np.sign(high)) if (abs(low-high)<=1e-28 and low*high>0
                                                and min(abs(low),abs(high))>1e-28) else 0
            pair.append((high,high-low,direction))
        print("force_N",g,q,pair)


def readings(y,x,error):
    return [dict(measured=point(a),model=point(b),error=error)
            for a,b in zip(y.ravel(),x.ravel(),strict=True)]


def replay(g,case):
    args = linked(case)
    family = args["family"]
    study = family["slit"]["receiver"]["study"]
    budget = study["error"]-study["margin"]
    candidate = run(g,[case],frozen=True,drive_radius=2e-5,return_replay=True)
    r,n = candidate["r"],candidate["n"]
    shift = (n-complex(*study["n"]))/study["index_radius"]
    coords = [(r-study["radius_nm"])/study["radius_error_nm"],shift.real,shift.imag]
    parent = sum(w*(x>=0) for w,x in zip((4,2,1),coords))
    child = sum(w*(x>=(.5 if x>=0 else -.5)) for w,x in zip((4,2,1),coords))
    beams = candidate["beams"]
    monitors = cycle(**family)["monitors"]
    distances = [abs(beams[q]-complex(*monitors[k]["center"]))/monitors[k]["radius"]
                 for q,k in zip((1j,-1j,1,-1),("+i","-i","+1","-1"))]
    change = max(abs(beams[q]/BEAMS[q]-1) for q in BEAMS)
    gain = candidate["visible_gain"]
    annular = 1/candidate["transfer"]
    print("candidate",g,r,n,parent,child,candidate["cycle_gain"],candidate["offset_deg"],
          gain,annular,beams,change,distances)
    assert 1j*beams[1j]==DRIVES[0] and DRIVES[1]==-DRIVES[0]
    forces(r,n,g)
    y,x = candidate["measured"],candidate["visible"]
    target = np.array([annulus(142.08,g,[4,10],16,24,True,q) for q in DRIVES])
    scans = case["direct"]
    risks = [sum(row["alpha"] for row in args[k]) for k in ("scans","annuli")]
    assert family["alpha"]+sum(risks)<=args["alpha"]
    assert len(scans)==len(DRIVES)==4 and y.shape==(4,9,2) and target.shape==(4,2)
    cover = [counts(family,candidate["signals"],candidate["energy"],beams,alpha=family["alpha"]),
             raw(scans,candidate["weights"],y,alpha=risks[0]),audit(scans,target,alpha=risks[1])]
    visible = readings(y,x,budget)
    visible_ok = check(source="synthetic",readings=visible,radius=.001)["status"]=="compatible"
    peaks = max(abs(candidate["cycle_residual"])),abs(gain*y-x).max()
    ok = (candidate["legal"] and change<=2e-5 and max(distances)<=1 and visible_ok and
          candidate["gap"]<1e-9 and max(peaks)<=budget and all(a==b for a,b in cover))
    print("base",g,cover,peaks,candidate["gap"],bool(ok))
    for delta in (0.,.001,.01):
        edges = corners(delta)
        ode = fields(r,n,edges,24,True)
        gap = abs(ode-fields(r,n,edges,16,False)).max()
        for error in (budget,budget-study["margin"]):
            joint = [item for row in ode for item in readings(target,row,error)]
            result = check(source="synthetic",readings=joint,radius=.001)
            if result["status"]=="compatible":
                a = complex(*result["approximate_gain"])
                peak = abs(a*target-ode).max()
                print("all_edges",g,delta,error,a,peak,
                      bool(ok and gap<1e-9 and abs(a-1)<=.001 and peak<=budget))
            else:
                print("all_edges",g,delta,error,"conflict",result["conflict"])
        for limits,row in zip(edges,ode,strict=True):
            ring = readings(target,row,budget)
            separate,shared = [check(source="synthetic",readings=rows,radius=.001)
                               for rows in (ring,visible+ring)]
            peak = abs(annular*target-row).max()
            frozen = ok and gap<1e-9 and abs(annular-1)<=.001 and peak<=budget
            print("edge",g,delta,limits.tolist(),gap,peak,bool(frozen),
                  separate["status"],separate.get("approximate_gain",separate.get("conflict")),
                  shared["status"],shared.get("conflict"))


if __name__=="__main__":
    for g,N,_,case in groups():
        if N==10**14:
            replay(g,case)
