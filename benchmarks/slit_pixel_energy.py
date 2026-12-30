"""Nonflat visible receivers and independently metered energy per angle."""
from slit_annular_drive import monitored,ports,np
from slit_polar_response import profile,reference


def integrate(angles,weights,slope,radius,g,counter,L,n):
    u,w = np.polynomial.legendre.leggauss(n)
    t = np.array(angles)[:,None,None]+.5*(np.array([-.75,-.25,.25,.75])[:,None]+u/4)
    ref = reference(532,radius,g,counter=counter,order=L,angles_deg=t.ravel())
    y = ref["amplitude"].reshape(len(angles),4,n,2)
    return np.einsum("ijuk,ikj,u->ik",y,weights,(1+1j*slope*u)*w/2)


def captures(paired=None,**options):
    rng = np.random.default_rng(761286) if paired is None else paired
    def frame(v,N):
        raw = [[int(rng.poisson(N*abs(v+s*r)**2/2+d)) for s,d in ((1,40),(-1,70))]
               for r in (1,1j,-1,-1j)]
        return dict(reference=1,events_per_unit=N,counts=raw,saturated=False)
    def power(E):
        return dict(count=int(rng.poisson(1e13*E+80)),dark=int(rng.poisson(800)),
                    duration_ratio=10,scale=[1e13,1e13],matched=True,unsaturated=True,
                    poisson=True,stable_dark=True)
    for args,drive,ratio,radius,g,N,tag,name,x,force,ready in monitored(paired,**options):
        if tag!=10 or name!="mixed":
            continue
        del args["amplitude_tail"]
        args.update(drive=drive,radial_envelope=dict(radius_max_nm=170,real_min=1.1,imag_max=.2,
                                                    abs_max=2,source="synthetic prior"))
        angles = [r["angle_deg"] for r in args["readings"]]
        j,k = np.indices((len(angles),2))
        _,actual = profile(angles)
        weights = actual[:,None,:]*(1+.002*np.cos(.51*j+.77*k))[:,:,None]*np.exp(
            .003j*np.sin(.87*j+.42*k))[:,:,None]
        gain = 1+8e-6*np.exp(1.1j)
        for slope in ((.35,.05) if paired is None else (.35,)):
            y = integrate(angles,weights,slope,radius,g,ratio,16,24)
            check = integrate(angles,weights,slope,radius,g,ratio,14,16)
            good = ready and abs(y-check).max()<=1e-9
            E = 4*np.sum(abs(weights)**2,axis=2)*(1+slope**2/3)
            for n in ((4,16) if paired is None else (4,)):
                repeat = n//4
                centers = (2*np.arange(repeat)+1)/repeat-1
                cells = (weights[:,:,:,None]*(1+1j*slope*centers)/repeat).reshape(len(angles),2,n)
                pilots,rows = [],[]
                for i,t in enumerate(angles):
                    pilot,row = dict(angle_deg=t),dict(angle_deg=t)
                    for c,key in enumerate(("S1","S2")):
                        pilot[key] = [frame(v,8e14/(2*n*len(angles))) for v in cells[i,c]]
                        pilot[key+"_power"] = power(E[i,c])
                        row[key] = frame(y[i,c]/gain,N)
                    pilots.append(pilot)
                    rows.append(row)
                args.update(readings=rows,edges=np.linspace(-1,1,n+1).tolist())
                yield args,pilots,radius,g,N,slope,n,good,E,x,force,weights


def challenge():
    for args,pilots,radius,g,N,slope,n,good,E,x,force,weights in captures():
        for mode in ("flat","pooled","local"):
            frames = pilots
            if mode=="flat":
                frames = [{k:v for k,v in r.items() if not k.endswith("_power")} for r in pilots]
            result = ports(**dict(args,pilots=frames,flat_bins=mode=="flat",pool_energy=mode=="pooled"))
            energy = result["calibration"].get("energy")
            calibrated = False if not energy else all(
                lo<=E[i,c]<=hi for c,key in enumerate(("S1","S2"))
                for i,(lo,hi) in enumerate(energy[key]))
            out = result["force"]
            poles = out.get("point_disks")
            covered = bool(poles) and all(abs(complex(*poles[key]["center"])-v)<=poles[key]["radius"]
                                          for key,v in zip(("forward","backward"),x))
            if "conditional_N" not in out:
                print(radius,g,N,slope,n,mode,good,calibrated,covered,out["status"],out["reason"])
                continue
            lo,hi = out["conditional_N"]
            print(radius,g,N,slope,n,mode,good,calibrated,covered,lo<=force<=hi,
                  hi< -1e-28 or lo>1e-28,hi-lo,lo,hi,force)


if __name__=="__main__":
    challenge()
