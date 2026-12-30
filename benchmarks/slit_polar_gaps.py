"""Drop polar caps, optionally reacquiring at nonuniform accessible centers."""
from slit_polar_response import np,nodes,synthetic,request,solve,profile,infer


def challenge(redistribute=False):
    from os_photonics.slit_polar import lobatto
    gain = 1+8e-6*np.exp(1.1j)
    angles = nodes(16)
    response,_ = profile(angles)
    for radius in (142.074,142.096):
        for g in (-.001,0,.001):
            bounds = {}
            for L in (5,8,12):
                task = dict(request(532,radius,g),max_order=L,force_tail=True)
                bounds[L] = solve(task)["result"]["standing"]["truncation"]
            for gap in (0,2,4):
                keep = slice(gap,len(angles)-gap)
                # Keep the original detector and noise indices even when moving centers.
                if redistribute:
                    angles = nodes(16)
                    angles[keep] = lobatto(len(angles[keep]),angles[gap],angles[-1-gap])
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
                for L,bound in bounds.items():
                    if bound["status"]!="bounded":
                        print("unresolved tail",radius,g,L,gap)
                        continue
                    out = infer(source=f"synthetic R={radius} nm g={g}",wavelength_nm=532,
                                irradiance_W_m2=1000,counter=[0,1],readings=rows[keep],
                                margin_N=1e-28,half_deg=.5,gain_radius=1e-5,order=L,
                                response=dict(response,weights=response["weights"][keep]),
                                amplitude_tail=bound["amplitude"])
                    if "conditional_N" not in out:
                        print(radius,g,L,gap,out["status"],out["reason"])
                        continue
                    lo,hi = out["conditional_N"]
                    print(radius,g,L,gap,good,lo<=force<=hi,hi< -1e-28 or lo>1e-28,
                          hi-lo,out["response"]["inverse_norm"],lo,hi,force)


if __name__=="__main__":
    import sys
    challenge("--lobatto" in sys.argv)
