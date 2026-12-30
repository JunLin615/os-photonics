"""Synthetic interferograms with detector-specific coherent background."""
import sys
import json
from copy import deepcopy
from slit_polar_response import np,nodes,synthetic,request,solve,profile,reference
from os_photonics.slit_polar import lobatto
from os_photonics.slit_pole_ports import solve as ports


def gradient(p):
    return (.35+.12j)*(-1)**p


def annulus(radius,g,limits,L,n,ramp=False,counter=1j):
    u,w = np.polynomial.legendre.leggauss(n)
    a,b = np.cos(np.deg2rad(limits))
    mu = (a+b+(a-b)*u)/2
    t = np.rad2deg(np.arccos(np.r_[mu,-mu]))
    ref = reference(532,radius,g,order=L,angles_deg=t,counter=counter)
    y = ref["amplitude"][:,0].reshape(2,n)
    if ramp=="cubic":
        y *= 1+.5j*(5*u**3-3*u)/2
    elif ramp=="even":
        y *= 1+.45j*(3*u*u-1)/2
    elif ramp:
        y *= np.array([1+gradient(p)*u+.11j*(3*u*u-1)/2 for p in (0,1)])
    return y@(w/2)


def cases(annuli,ramp,energy=False,counter=1j,paired=None):
    rng = np.random.default_rng(761276 if counter!=1j else 761273 if energy=="cubic" else 761269 if energy else 761265 if ramp else 761261 if annuli else 761255)
    settings = [(1,4),(4,10)] if ramp else [(0,1),(1,4),(4,10)] if annuli else [1,-1]
    gain = 1+8e-6*np.exp(1.1j)
    labels = ("S1","S2")
    def frame(v,N):
        raw = [[int(rng.poisson(N*abs(v+s*r)**2/2+d)) for s,d in ((1,40),(-1,70))]
               for r in (1,1j,-1,-1j)]
        return dict(reference=1,events_per_unit=N,counts=raw,saturated=False)
    n = 9
    angles = lobatto(n,nodes(16)[4],nodes(16)[-5])
    response,actual = profile(angles)
    j,k = np.indices((n,2))
    factor = (1+.002*np.cos(.51*j+.77*k))*np.exp(.003j*np.sin(.87*j+.42*k))
    weights = actual[:,None,:]*factor[:,:,None]
    if paired is not None:
        rng = paired
        settings = [(4,10)]
    for radius in ((142.08,) if paired is not None else (142.074,142.096)):
        for g in ((.001,0) if paired is not None else (-.001,0,.001)):
            task = dict(request(532,radius,g),max_order=8,force_tail=True)
            task["counter"] = dict(amplitude=[float(counter.real),float(counter.imag)])
            bound = solve(task)["result"]["standing"]["truncation"]
            if bound["status"]!="bounded":
                print("unresolved tail",radius,g)
                continue
            force,y = synthetic(radius,g,angles,16,24,counter=counter)
            f0,y0 = synthetic(radius,g,angles,14,16,counter=counter)
            x,x0 = [reference(532,radius,g,order=L,angles_deg=(0,180),counter=counter)["amplitude"][:,0]
                    for L in (16,14)]
            good = (abs(force-f0)<=1e-28 and abs((y-y0)*factor).max()<=1e-9
                    and abs(x-x0).max()<=1e-9)
            for N in (10**11,10**14):
                forms = [("mixed",True),("even","even")] if energy else [("normal",ramp)]
                if paired is not None:
                    forms = [("mixed",True)]
                if energy=="cubic":
                    forms = [("cubic","cubic")]
                for setting,(name,shape) in [(s,f) for s in settings for f in forms]:
                    pilot = 1 if annuli else setting
                    signal = x
                    ready = good
                    if annuli:
                        signal = annulus(radius,g,setting,16,24,shape,counter)
                        ready = good and abs(signal-annulus(radius,g,setting,14,16,shape,counter)).max()<=1e-9
                    pilots = [dict(angle_deg=t,**{
                        label:[frame(v,8e14/(8*n)) for v in weights[i,c]]
                        for c,label in enumerate(labels)}) for i,t in enumerate(angles)]
                    rows = [dict(angle_deg=t,**{
                        label:frame(y[i,c]*factor[i,c]/gain,N)
                        for c,label in enumerate(labels)}) for i,t in enumerate(angles)]
                    args = dict(source=f"synthetic R={radius} nm g={g}",wavelength_nm=532,
                                irradiance_W_m2=1000,counter=[0,1],readings=rows,
                                margin_N=1e-28,half_deg=.5,gain_radius=1e-5,order=8,
                                amplitude_tail=bound["amplitude"],residual_margin=1e-10,
                                pilots=pilots,edges=response["edges"],alpha=.05/(36 if annuli and not ramp else 24),
                                ideal_steps=True,stationary=True,independent_poisson=True,
                                matched=True,flat_bins=True,field_margin=1.001e-9)
                    if ramp:
                        args.update(ramps={},annular_l1=[.31,.31])
                    for p,key in enumerate(("forward","backward")):
                        h = (.83+.04*p)*np.exp(1j*(.21-.35*p))
                        b = (.28+.02*p)*np.exp(1j*(.57+.83*p))
                        args[key] = dict(input=[pilot,0],blank=frame(b,N),
                                         pilot=frame(b+h*pilot,N),signal=frame(b+h*signal[p],N))
                        if ramp:
                            args["ramps"][key] = frame(b+h*(0 if shape in ("even","cubic") else gradient(p)/3),N)
                    if annuli:
                        args["annuli_deg"] = [setting,setting]
                    tag = setting[1] if annuli else pilot
                    yield args,radius,g,N,tag,name,x,force,ready,rng


def challenge(export,annuli,ramp):
    for args,radius,g,N,tag,name,x,force,ready,rng in cases(annuli,ramp):
        if export:
            print(json.dumps(args))
            return
        modes = ("mean","point") if annuli else ("shared","separate","omit")
        for mode in (("ignore","l1","moment") if ramp else modes):
            case = deepcopy(args)
            if ramp and mode!="moment":
                del case["ramps"]
                if mode=="ignore":
                    del case["annular_l1"]
            if mode=="point":
                del case["annuli_deg"]
            if mode=="omit":
                # Force the measured blank center to zero, rounding each
                # pair total down to an even count.
                for key in ("forward","backward"):
                    for pair in case[key]["blank"]["counts"]:
                        pair[:] = [sum(pair)//2]*2
            result = ports(**case,shared_blank=mode!="separate")
            if mode=="moment":
                ready = ready and all(abs(complex(*d["center"])-gradient(p)/3)<=d["radius"]
                                      for p,d in enumerate(result["annular_moments"]))
            recovered = result["force"].get("point_disks",result)
            poles = [recovered[key] for key in ("forward","backward")]
            errors = [abs(complex(*d["center"])-v) for d,v in zip(poles,x)]
            covered = all(e<=d["radius"] for e,d in zip(errors,poles))
            out = result["force"]
            if "conditional_N" not in out:
                print(radius,g,N,tag,mode,ready,covered,out["status"],out["reason"])
                continue
            lo,hi = out["conditional_N"]
            print(radius,g,N,tag,mode,ready,covered,lo<=force<=hi,
                  hi< -1e-28 or lo>1e-28,hi-lo,max(d["radius"] for d in poles),lo,hi,force)


if __name__=="__main__":
    ramp = "--ramp" in sys.argv
    challenge("--export" in sys.argv,ramp or "--annuli" in sys.argv,ramp)
