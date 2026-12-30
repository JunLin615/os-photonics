"""Price and allocate visible full-slit masks from held-out segmented frames."""
from slit_pixel_energy import captures,np,ports
from os_photonics.slit_exposure import mask_design


def recordings(paired=None,**options):
    rng = np.random.default_rng(761295) if paired is None else paired
    def frame(v,N):
        raw = [[int(rng.poisson(N*abs(v+s*r)**2/2+d)) for s,d in ((1,40),(-1,70))]
               for r in (1,1j,-1,-1j)]
        return dict(reference=1,events_per_unit=N,counts=raw,saturated=False)
    bounds = [2e-7,1e-4,1e-3]
    errors = .8*np.array(bounds)*np.exp(1j*(.61+.83*np.arange(3)))
    u,w = np.polynomial.legendre.leggauss(6)
    t = np.array([-.75,-.25,.25,.75])[:,None]+u/4
    mask = np.stack([np.ones_like(t),t,(3*t*t-1)/2])+errors[:,None,None]
    for args,pilots,radius,g,N,slope,n,good,E,x,force,weights in captures(paired,**options):
        if n!=4:
            continue
        moments = np.einsum("icj,mju,u->icm",weights,mask,(1+1j*slope*u)*w/2)
        plan = mask_design(source="synthetic",pilots=pilots,edges=args["edges"],order=8,
                           half_deg=.5,fraction=.98,minimum=1e9,maximum=1e14)
        for method in ("equal","designed"):
            rates = plan[method]
            frames = [dict(row,**{ch:[frame(v,r) for v,r in zip(moments[i,c],rates)]
                               for c,ch in enumerate(("S1","S2"))})
                      for i,row in enumerate(pilots)]
            total = sum(sum(pair) for row in frames for ch in ("S1","S2")
                        for f in row[ch] for pair in f["counts"])
            yield dict(args,edges=None,pilots=frames,flat_bins=False),bounds,method,(
                radius,g,N,slope,method),good,total/plan["counts"],x,force


def challenge():
    for args,bounds,method,tag,good,ratio,x,force in recordings():
        for name,mask_error in (("actual",bounds),("ideal",[0.]*3),("broad",[.001]*3)):
            case = dict(args,pixel_masks=mask_error)
            result = ports(**case)
            prefix = (*tag,name,good,ratio)
            if result["status"]!="bounded":
                print(*prefix,result["status"])
                continue
            out = result["force"]
            poles = out["point_disks"]
            covered = all(abs(complex(*poles[key]["center"])-v)<=poles[key]["radius"]
                          for key,v in zip(("forward","backward"),x))
            lo,hi = out["conditional_N"]
            print(*prefix,covered,lo<=force<=hi,hi< -1e-28 or lo>1e-28,hi-lo,lo,hi,force)


if __name__=="__main__":
    challenge()
