"""Independent propagation and bin integration for a nonuniform polar receiver."""
from slit_polar import nodes,request,solve,infer,np,reference


def profile(angles):
    u = np.array([-.75,-.25,.25,.75])
    nominal = (1+.18*u)*np.exp(1j*(.11*u+.04*u*u))/4
    phase = np.arange(len(angles))[:,None]*.41+np.arange(4)*.73
    actual = nominal+2e-7*np.exp(1j*phase)
    bins = [[float(w.real),float(w.imag)] for w in nominal]
    return dict(weights=[bins for _ in angles],edges=[-1,-.5,0,.5,1],radius=1e-6),actual


def synthetic(radius,g,angles,modes,n,*,counter=1j):
    _,actual = profile(angles)
    x,w = np.polynomial.legendre.leggauss(n)
    centers = np.array([-.75,-.25,.25,.75])
    t = np.array(angles)[:,None,None]+.5*(centers[:,None]+x/4)
    ref = reference(532,radius,g,counter=counter,order=modes,angles_deg=t.ravel())
    y = ref["amplitude"].reshape(len(angles),4,n,2)
    return ref["force"],np.einsum("iknc,ik,n->ic",y,actual,w/2)


def challenge():
    gain = 1+8e-6*np.exp(1.1j)
    for radius in (142.075,142.095):
        for g in (-.001,0,.001):
            for L in (5,8,12):
                angles = nodes(L)
                response,_ = profile(angles)
                task = dict(request(532,radius,g),max_order=L,force_tail=True)
                bound = solve(task)["result"]["standing"]["truncation"]
                if bound["status"]!="bounded":
                    print("unresolved tail",radius,g,L)
                    continue
                force,y = synthetic(radius,g,angles,16,24)
                f0,y0 = synthetic(radius,g,angles,14,16)
                good = abs(force-f0)<=1e-28 and abs(y-y0).max()<=1e-9
                rows = []
                for j,t in enumerate(angles):
                    row = dict(angle_deg=t)
                    for k,label in enumerate(("S1","S2")):
                        v = y[j,k]/gain+.8e-6*np.exp(1j*(.71*j+1.1*k))
                        row[label] = dict(center=[float(v.real),float(v.imag)],radius=1e-6+1.001e-9)
                    rows.append(row)
                args = dict(source=f"synthetic R={radius} nm g={g}",wavelength_nm=532,
                            irradiance_W_m2=1000,counter=[0,1],readings=rows,
                            margin_N=1e-28,half_deg=.5,gain_radius=1e-5)
                for name in ("calibrated","flat","zero"):
                    out = infer(**args,response=None if name=="flat" else response,
                                amplitude_tail=0 if name=="zero" else bound["amplitude"])
                    if "conditional_N" not in out:
                        print("unresolved",radius,g,L,name,out)
                        continue
                    lo,hi = out["conditional_N"]
                    print(radius,g,L,name,good,lo<=force<=hi,hi< -1e-28 or lo>1e-28,hi-lo,
                          bound["amplitude"],lo,hi,force)


if __name__=="__main__":
    challenge()
