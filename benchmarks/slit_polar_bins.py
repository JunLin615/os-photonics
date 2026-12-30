"""Meter the unresolved coherent detector structure with matched local power."""
from slit_polar import np,reference,request,solve,infer,nodes
from os_photonics.slit_response_matrix import calibrate


def synthetic(radius,g,angles,n,modes,order,*,counter=1j,shift=None):
    x,w = np.polynomial.legendre.leggauss(order)
    u = (2*np.arange(n)[:,None]+1+x)/n-1
    H = (1+.18*u)*np.exp(1j*(.11*u+.04*u*u+.015*np.sign(u-.25)))
    t = np.array(angles)[:,None,None]+.5*u
    def read(offset):
        return reference(532,radius,g,counter=counter,order=modes,angles_deg=(t+offset).ravel())
    if shift is None:
        ref = read(0)
        y = ref["amplitude"].reshape(len(angles),n,order,2)
    else:
        columns = []
        for k in range(2):
            offset = shift+8e-5*np.cos(.7*np.arange(len(angles))+.9*k)
            ref = read(offset[:,None,None])
            columns.append(ref["amplitude"][:,k].reshape(len(angles),n,order))
        y = np.stack(columns,axis=-1)
    c = w/(2*n)
    return ref["force"],np.einsum("iknc,kn,n->ic",y,H,c),H@c,sum(abs(H)**2@c)


def challenge():
    rng = np.random.default_rng(751217)
    gain = 1+8e-6*np.exp(1.1j)
    angles = nodes(8)
    def frame(y):
        raw = [[int(rng.poisson(1e14*abs(y+s*r)**2/2+d)) for s,d in ((1,40),(-1,70))]
               for r in (1,1j,-1,-1j)]
        return dict(reference=1,events_per_unit=1e14,counts=raw,saturated=False)
    for radius in (142.075,142.095):
        for g in (-.001,0,.001):
            task = dict(request(532,radius,g),max_order=8,force_tail=True)
            bound = solve(task)["result"]["standing"]["truncation"]
            if bound["status"]!="bounded":
                print("unresolved tail",radius,g)
                continue
            for n in (8,32):
                force,y,m,E = synthetic(radius,g,angles,n,16,24)
                f0,y0,m0,E0 = synthetic(radius,g,angles,n,14,16)
                good = (abs(force-f0)<=1e-28 and abs(y-y0).max()<=1e-9
                        and abs(m-m0).max()<=1e-12 and abs(E-E0)<=1e-12)
                pilots = [frame(v) for v in m]
                power = dict(count=int(rng.poisson(1e14*E*(1+.8e-6)+80)),dark=int(rng.poisson(800)),
                             scale=[1e14*(1-1e-6),1e14*(1+1e-6)],duration_ratio=10,
                             matched=True,unsaturated=True,poisson=True,stable_dark=True)
                out = calibrate(source="synthetic detector",angles=angles,
                                edges=np.linspace(-1,1,n+1).tolist(),pilots=pilots,power=power,
                                alpha=.05/12,ideal_steps=True,stationary=True,
                                independent_poisson=True,matched=True,pilot_margin=1e-12)
                response = out["response"]
                covered = out["energy"][0]<=E<=out["energy"][1] and all(
                    abs(complex(*w)-v)<=e for w,v,e in zip(response["weights"][0],m,response["bin_errors"]))
                flat = dict(edges=response["edges"],weights=response["weights"],
                            radius=sum(response["bin_errors"]))
                rows = []
                for j,t in enumerate(angles):
                    row = dict(angle_deg=t)
                    for k,label in enumerate(("S1","S2")):
                        v = y[j,k]/gain+.8e-6*np.exp(1j*(.71*j+1.1*k))
                        row[label] = dict(center=[float(v.real),float(v.imag)],radius=1e-6+1.001e-9)
                    rows.append(row)
                args = dict(source=f"synthetic R={radius} nm g={g}",wavelength_nm=532,
                            irradiance_W_m2=1000,counter=[0,1],readings=rows,
                            margin_N=1e-28,half_deg=.5,gain_radius=1e-5,amplitude_tail=bound["amplitude"])
                replay = dict(flat_bins=True,edges=response["edges"],weights=response["weights"],
                              bin_errors=response["bin_errors"])
                for label,setting in (("energy",response),("flat",flat),("flat_replay",replay)):
                    result = infer(**args,response=setting)
                    lo,hi = result["conditional_N"]
                    print(radius,g,n,label,good,covered,lo<=force<=hi,hi< -1e-28 or lo>1e-28,
                          hi-lo,lo,hi,force,out["residual"])


if __name__=="__main__":
    challenge()
