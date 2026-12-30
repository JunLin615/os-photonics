"""Matched flat-bin detector pilots at each polar center and polarization."""
from slit_polar_response import np,nodes,synthetic,request,solve,profile,infer
from os_photonics.slit_polar import lobatto
from os_photonics.slit_response_matrix import calibrate_pixels


def challenge():
    rng = np.random.default_rng(761245)
    gain = 1+8e-6*np.exp(1.1j)
    labels = ("S1","S2")
    def frame(v,N):
        raw = [[int(rng.poisson(N*abs(v+s*r)**2/2+d)) for s,d in ((1,40),(-1,70))]
               for r in (1,1j,-1,-1j)]
        return dict(reference=1,events_per_unit=N,counts=raw,saturated=False)
    for radius in (142.074,142.096):
        for g in (-.001,0,.001):
            task = dict(request(532,radius,g),max_order=8,force_tail=True)
            bound = solve(task)["result"]["standing"]["truncation"]
            if bound["status"]!="bounded":
                print("unresolved tail",radius,g)
                continue
            for gap in (0,2,4):
                n = 17-2*gap
                angles = lobatto(n,nodes(16)[gap],nodes(16)[-1-gap])
                response,actual = profile(angles)
                j,k = np.indices((n,2))
                factor = (1+.002*np.cos(.51*j+.77*k))*np.exp(.003j*np.sin(.87*j+.42*k))
                weights = actual[:,None,:]*factor[:,:,None]
                force,y = synthetic(radius,g,angles,16,24)
                f0,y0 = synthetic(radius,g,angles,14,16)
                good = abs(force-f0)<=1e-28 and abs((y-y0)*factor).max()<=1e-9
                rows = []
                for i,t in enumerate(angles):
                    row = dict(angle_deg=t)
                    for c,label in enumerate(labels):
                        v = y[i,c]*factor[i,c]/gain+.8e-6*np.exp(1j*(.71*i+1.1*c))
                        row[label] = dict(center=[float(v.real),float(v.imag)],radius=1e-6+1.001e-9)
                    rows.append(row)
                args = dict(source=f"synthetic R={radius} nm g={g}",wavelength_nm=532,
                            irradiance_W_m2=1000,counter=[0,1],readings=rows,
                            margin_N=1e-28,half_deg=.5,gain_radius=1e-5,order=8,
                            amplitude_tail=bound["amplitude"])
                for scale in (8e14,8e16):
                    pilots = [dict(angle_deg=t,**{
                        label:[frame(v,scale/(8*n)) for v in weights[i,c]]
                        for c,label in enumerate(labels)}) for i,t in enumerate(angles)]
                    result = calibrate_pixels(source="synthetic",edges=response["edges"],pilots=pilots,
                                              alpha=.05/36,ideal_steps=True,stationary=True,
                                              independent_poisson=True,matched=True,flat_bins=True)
                    pixels = result["response"]
                    common = dict(pixels["S1"],weights=[pixels["S1"]["weights"][n//2]]*n)
                    for name,model in (("pixels",pixels),("common",common)):
                        covered = True
                        for c,label in enumerate(labels):
                            r = model[label] if name=="pixels" else model
                            W = np.array(r["weights"])
                            err = abs(W[:,:,0]+1j*W[:,:,1]-weights[:,c]).sum(axis=1)
                            covered &= bool(err.max()<=r["radius"])
                        out = infer(**args,response=model)
                        if "conditional_N" not in out:
                            print(radius,g,gap,scale,name,good,covered,out["status"],out["reason"])
                            continue
                        lo,hi = out["conditional_N"]
                        print(radius,g,gap,scale,name,good,covered,lo<=force<=hi,
                              hi< -1e-28 or lo>1e-28,hi-lo,lo,hi,force)


if __name__=="__main__":
    challenge()
