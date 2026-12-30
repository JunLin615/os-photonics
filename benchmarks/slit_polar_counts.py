"""Synthetic raw ports including absolute quadratures and a reverse monitor."""
import sys
import json
from slit_polar import nodes,synthetic,request,solve,np
from os_photonics.slit_polar_counts import solve as counts
from os_photonics.slit_reference import _disk


def challenge(export=False,retune=False):
    rng = np.random.default_rng(751202 if retune else 751198)
    ratio = 1+1.6e-5*np.exp(.71j)
    actual = 1j*ratio
    gain = 1+8e-6*np.exp(1.1j)
    anchor = .87*np.exp(-.15j)
    steps = 2*np.exp(1j*np.deg2rad([-.32,90.64,179.27,271.12]))
    ideal = (2,2j,-2,-2j)
    def frame(v,N,refs=steps):
        raw = [[int(rng.poisson(N*abs(v+s*ref)**2/2+d)) for s,d in ((1,40),(-1,70))]
               for ref in refs]
        return dict(reference=2,events_per_unit=N,counts=raw,saturated=False)
    for radius in (142.07,142.08,142.09):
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
            targets = []
            if retune:
                for q in (0,-1j,.9999j,1.0001j,1):
                    f,v = synthetic(radius,g,16,48,counter=q)
                    f0,v0 = synthetic(radius,g,14,32,counter=q)
                    good &= abs(f-f0)<=1e-28 and abs(v-v0).max()<=1e-9
                    targets.append(([q.real,q.imag],f))
            for N in (10**10,10**13):
                rows = [dict(angle_deg=t,S1=frame(u/gain,N),S2=frame(v/gain,N))
                        for t,(u,v) in zip(nodes(12),y)]
                case = dict(source=f"synthetic R={radius} nm g={g}",wavelength_nm=532,
                            irradiance_W_m2=1000,readings=rows,half_deg=.5,gain_radius=1e-5,
                            axes=dict(real=frame(1,N),imag=frame(1j,N),stable=True),
                            alpha=.05/18,stationary=True,independent_poisson=True,
                            amplitude_tail=bound["amplitude"],margin_N=1e-28,field_margin=1.001e-9,
                            monitor=dict(forward=frame(anchor,N,ideal),reverse=frame(actual*anchor,N,ideal),
                                         matched=True,source="synthetic monitor",ideal_steps=True,
                                         stationary=True,transfer=1e-6,independent_poisson=True))
                if targets:
                    case["targets"] = [t for t,f in targets]
                if export:
                    print(json.dumps(case))
                    return
                out = counts(**case)
                beam = out["monitor"]
                covered = abs(complex(*beam["center"])-ratio)<=beam["radius"]
                invalid = True
                for i,row in enumerate(out["readings"]):
                    for k,ch in enumerate(("S1","S2")):
                        d = row[ch]
                        v = y[i,k]/gain
                        covered &= abs(complex(*d["center"])-v)<=d["radius"]
                        x,e = _disk(rows[i][ch],case["alpha"]/60,case["source"])
                        invalid &= abs(x-v)<=e+case["field_margin"]
                for (target,truth),pred in zip(targets,out.get("predictions",[])):
                    for key in ("shared","independent"):
                        lo,hi = pred[key]["conditional_N"]
                        print("transfer",radius,g,N,complex(*target),key,good,covered,
                              lo<=truth<=hi,hi< -1e-28 or lo>1e-28,hi-lo,lo,hi,truth)
                for key in ("shared","independent"):
                    lo,hi = out[key]["conditional_N"]
                    print(radius,g,N,key,good,covered,lo<=force<=hi,hi< -1e-28 or lo>1e-28,
                          hi-lo,lo,hi,"invalid_fields",invalid)


if __name__=="__main__":
    challenge("--export" in sys.argv,"--retune" in sys.argv)
