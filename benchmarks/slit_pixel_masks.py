"""Full-slit Legendre injections on fixed illuminated visible receivers."""
from slit_pixel_energy import captures,np,ports


def challenge():
    rng = np.random.default_rng(761290)
    def frame(v,N):
        raw = [[int(rng.poisson(N*abs(v+s*r)**2/2+d)) for s,d in ((1,40),(-1,70))]
               for r in (1,1j,-1,-1j)]
        return dict(reference=1,events_per_unit=N,counts=raw,saturated=False)
    def total(data):
        return sum(sum(pair) for row in data for ch in ("S1","S2")
                   for f in row[ch] for pair in f["counts"])
    u,w = np.polynomial.legendre.leggauss(6)
    t = np.array([-.75,-.25,.25,.75])[:,None]+u/4
    mask = np.stack([np.ones_like(t),t,(3*t*t-1)/2])
    for args,pilots,radius,g,N,slope,n,good,E,x,force,weights in captures():
        if n!=4:
            continue
        moments = np.einsum("icj,mju,u->icm",weights,mask,(1+1j*slope*u)*w/2)
        for count in (2,3):
            frames = [dict(row,**{ch:[frame(v,8e14/(count*2*len(pilots)))
                                     for v in moments[i,c,:count]]
                               for c,ch in enumerate(("S1","S2"))})
                      for i,row in enumerate(pilots)]
            for error in (0.,.001):
                case = dict(args,edges=None,pilots=frames,flat_bins=False,pixel_masks=[error]*count)
                result = ports(**case)
                energy = result["calibration"]["energy"]
                calibrated = all(lo<=E[i,c]<=hi for c,key in enumerate(("S1","S2"))
                                 for i,(lo,hi) in enumerate(energy[key]))
                out = result["force"]
                poles = out.get("point_disks")
                covered = bool(poles) and all(abs(complex(*poles[key]["center"])-v)<=poles[key]["radius"]
                                              for key,v in zip(("forward","backward"),x))
                if "conditional_N" not in out:
                    print(radius,g,N,slope,count,error,good,calibrated,covered,out["status"],out["reason"])
                    continue
                lo,hi = out["conditional_N"]
                print(radius,g,N,slope,count,error,good,calibrated,covered,lo<=force<=hi,
                      hi< -1e-28 or lo>1e-28,hi-lo,total(pilots),total(frames),lo,hi,force)


if __name__=="__main__":
    challenge()
