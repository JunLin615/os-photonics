"""Absolute slit readout with a shared complex calibration and measured beam disk."""
from copy import deepcopy
from slit_polar import nodes,synthetic,infer,request,solve,np


def challenge():
    actual = 1j*(1+1.6e-5*np.exp(.71j))
    for radius in (142.065,142.085,142.105):
        for g in (-.001,0,.001):
            task = dict(request(532,radius,g),force_tail=True,
                        counter=dict(amplitude=[float(actual.real),float(actual.imag)]))
            bound = solve(task)["result"]["standing"]["truncation"]
            if bound["status"]!="bounded":
                print("unresolved tail",radius,g)
                continue
            force,y = synthetic(radius,g,16,48,counter=actual)
            f0,y0 = synthetic(radius,g,14,32,counter=actual)
            good = abs(force-f0)<=1e-28 and abs(y-y0).max()<=1e-9
            for r in (1e-5,1e-4):
                gain = 1+.8*r*np.exp(1.1j)
                rows = []
                for j,t in enumerate(nodes(12)):
                    row = dict(angle_deg=t)
                    for k,label in enumerate(("S1","S2")):
                        v = y[j,k]/gain+.8e-6*np.exp(1j*(.71*j+1.1*k))
                        row[label] = dict(center=[float(v.real),float(v.imag)],radius=1e-6+1e-9/(1-r))
                    rows.append(row)
                args = dict(source=f"synthetic R={radius} nm g={g}",wavelength_nm=532,
                            irradiance_W_m2=1000,counter=[0,1],counter_radius=2e-5,
                            amplitude_tail=bound["amplitude"],margin_N=1e-28,half_deg=.5)
                separate = deepcopy(rows)
                for row in separate:
                    for key in ("S1","S2"):
                        d = row[key]
                        d["radius"] = (1+r)*d["radius"]+r*abs(complex(*d["center"]))
                for label,data,width in (("shared",rows,r),("independent",separate,0),("invalid",rows,0)):
                    out = infer(**args,readings=data,gain_radius=width)
                    lo,hi = out["conditional_N"]
                    print(radius,g,r,label,good,lo<=force<=hi,hi< -1e-28 or lo>1e-28,hi-lo,lo,hi,force)


if __name__=="__main__":
    challenge()
