"""Conditional polar readout against independent radial propagation and quadrature."""
import json
import sys
import numpy as np
from radial_reference import reference,request
from os_photonics import solve
from os_photonics.slit_polar import nodes,infer


def synthetic(radius,g,order,n,*,counter=1j):
    t = np.array(nodes(12))
    x,w = np.polynomial.legendre.leggauss(n)
    ref = reference(532,radius,g,counter=counter,order=order,angles_deg=(t[:,None]+.5*x).ravel())
    return ref["force"],np.einsum("ijk,j->ik",ref["amplitude"].reshape(len(t),n,2),w/2)


def challenge(export):
    for radius in (142.06,142.08,142.10):
        for g in (-.001,0,.001):
            task = dict(request(532,radius,g),force_tail=True)
            bound = solve(task)["result"]["standing"]["truncation"]
            if bound["status"]!="bounded":
                print("unresolved tail",radius,g)
                continue
            force,y = synthetic(radius,g,16,48)
            f0,y0 = synthetic(radius,g,14,32)
            good = abs(force-f0)<=1e-28 and abs(y-y0).max()<=1e-9
            for error in (1e-4,1e-6):
                rows = []
                for j,t in enumerate(nodes(12)):
                    row = dict(angle_deg=t)
                    for k,label in enumerate(("S1","S2")):
                        v = y[j,k]+.8*error*np.exp(1j*(.71*j+1.1*k))
                        row[label] = dict(center=[float(v.real),float(v.imag)],radius=error+1e-9)
                    rows.append(row)
                args = dict(source=f"synthetic R={radius} nm g={g}",wavelength_nm=532,
                            irradiance_W_m2=1000,counter=[0,1],readings=rows,
                            amplitude_tail=bound["amplitude"],margin_N=1e-28,half_deg=.5)
                if export:
                    print(json.dumps(args))
                    return
                for h in (.5,0):
                    out = infer(**dict(args,half_deg=h))
                    lo,hi = out["conditional_N"]
                    print(radius,g,error,h,"resolved",good,"truth",force,"covered",lo<=force<=hi,
                          "decided",hi< -1e-28 or lo>1e-28,lo,hi,"tail",bound["amplitude"])


if __name__=="__main__":
    challenge("--export" in sys.argv)
