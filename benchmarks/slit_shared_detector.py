"""Shared detector gain applied in the same direction on both instruments."""
from slit_detector_family import groups,linked,compare
from slit_visible_witness import np,profile,visible,integrate,GAIN,DRIVES
from slit_annular_witness import annulus,model
from os_photonics.slit_fixed_gain import check


def point(v):
    return [float(v.real),float(v.imag)]


def fixed(g,scans):
    angles = [row["angle_deg"] for row in scans[0]["readings"]]
    j,k = np.indices((len(angles),2))
    _,actual = profile(angles)
    weights = actual[:,None,:]*(1+.002*np.cos(.51*j+.77*k))[:,:,None]*np.exp(
        .003j*np.sin(.87*j+.42*k))[:,:,None]
    r,n = ((142.09999999980002,1.500011353667883+.010032754932892525j)
           if g else (142.08,1.5+.01j))
    y = np.array([integrate(angles,weights,.35,142.08,g,q,16,24) for q in DRIVES])/GAIN
    p = np.array([annulus(142.08,g,[4,10],16,24,True,q) for q in DRIVES])
    v = visible(angles,weights,r,n,16,24,True)
    a = np.array([model(r,n,q,24,True) for q in DRIVES])
    def disks(name,observed,predicted):
        return {name+str(key):dict(measured=point(observed[key]),model=point(predicted[key]),error=.0000999)
                for key in np.ndindex(observed.shape)}
    first = disks("visible",y,v)
    second = disks("annular",p,a)
    for group in (first,second,{**first,**second}):
        result = check(source="synthetic",radius=.001,readings=list(group.values()))
        result.pop("radical",None)
        if "conflict" in result:
            result["labels"] = [list(group)[i] if i>=0 else "gain" for i in result["conflict"]]
        print("fixed",g,len(group),result)


if __name__=="__main__":
    for g,N,batch,case in groups():
        if N==10**11:
            fixed(g,case["direct"])
        for mode in ("separate","shared"):
            out = compare(**linked(case),annular_radius=.001,annular_gain=mode)
            print(g,N,mode,out["status"],out["scores"]["all"]["signed_lower"])
